classdef OpticalEngine
    % OpticalEngine  Ray tracing engine for geometric optics with symplectic structure
    %
    %   This class implements the Hamiltonian ray tracing formalism described in
    %   Shang & Ma (2025). It supports reflection and refraction at spherical,
    %   conic, and freeform surfaces (defined by monomials x^m * y^n). All
    %   operations are fully vectorized for multiple rays.
    %
    %   Surface structure fields:
    %       .R       - radius of curvature (scalar, Inf for plane)
    %       .K       - conic constant (scalar)
    %       .dist    - signed distance to next surface along optical axis (mm)
    %       .type    - 'Mirror' or 'Refract'
    %       .n1, .n2 - refractive indices before and after surface (for Refract)
    %       .PolyCoef - optional [m, n, w] matrix for monomial perturbations
    %
    %   Reference: R. Shang, D. Ma, "Optical Caustics as Lagrangian Singularities",
    %              Section 4 (Three-Dimensional Phase Space Optics).
    %
    %   See also: Master_Verification

    methods (Static)

        function [Q_out, P_out] = TraceSystem(Q_in, P_in, Surfaces)
            % TRACESYSTEM  Propagate rays through a sequence of optical surfaces
            %
            %   [Q_out, P_out] = OpticalEngine.TraceSystem(Q_in, P_in, Surfaces)
            %
            %   Inputs:
            %       Q_in     : 2×N array of initial ray positions (x,y) at z=0 (mm)
            %       P_in     : 2×N array of initial optical momenta (px,py)
            %       Surfaces : struct array with fields described above
            %
            %   Outputs:
            %       Q_out    : 2×N positions (x,y) at exit of last surface (z = final)
            %       P_out    : 2×N momenta (px,py) after last surface
            %
            %   Rays are traced sequentially. At each surface we solve for the
            %   intersection point (Newton iteration) and then apply the appropriate
            %   reflection/refraction law. The optical momentum p satisfies |p| = n
            %   (homogeneous medium) and the z‑component is reconstructed from
            %   pz = sqrt( n^2 - px^2 - py^2 ). For mirrors, n is implicitly 1.

            N = size(Q_in, 2);
            % Expand to 3D: initial positions (x,y,0) and directions (px,py,pz)
            Q = [Q_in; zeros(1, N)];
            P = [P_in; sqrt(1 - sum(P_in.^2, 1))];   % pz > 0 (forward propagation)

            for idx = 1:numel(Surfaces)
                S = Surfaces(idx);

                % --- Intersection with current surface ---
                % Start with a linear guess based on axial distance to the surface vertex
                dz_to_vertex = S.dist - Q(3,:);
                L_guess = dz_to_vertex ./ (P(3,:) + eps);   % avoid division by zero

                % Newton iteration to find exact intersection
                for iter = 1:30
                    % Trial point on ray
                    X_trial = Q + P .* L_guess;
                    x = X_trial(1,:); y = X_trial(2,:); z_ray = X_trial(3,:);

                    % Surface sagitta at (x,y)
                    [z_surf, grad] = OpticalEngine.SagAndGrad(x, y, S);

                    % Residual: ray z - (surface z + vertex offset)
                    % The surface vertex is at z = S.dist (optical axis position)
                    F = z_ray - (z_surf + S.dist);

                    if max(abs(F)) < 1e-12
                        break;
                    end

                    % Derivative dF/dL = Pz - (dz/dx * Px + dz/dy * Py)
                    dFdL = P(3,:) - (grad(1,:) .* P(1,:) + grad(2,:) .* P(2,:));

                    % Newton update (avoid division by zero)
                    L_guess = L_guess - F ./ (dFdL + eps);
                end

                % Intersection point (exact to machine precision)
                X_int = Q + P .* L_guess;

                % --- Interaction with surface ---
                % Compute unit normal (pointing in the direction of propagation)
                [~, grad, Normal] = OpticalEngine.SagAndGrad(X_int(1,:), X_int(2,:), S);
                % Normal is a 3×N matrix, already unit length

                if strcmp(S.type, 'Mirror')
                    % Reflection law: p_out = p_in - 2 (p_in·N) N
                    dotPN = sum(P .* Normal, 1);
                    P = P - 2 * dotPN .* Normal;

                elseif strcmp(S.type, 'Refract')
                    % Refraction (Snell's law in Hamiltonian form)
                    % Requires refractive indices n1 (before) and n2 (after)
                    if ~isfield(S, 'n1') || ~isfield(S, 'n2')
                        error('OpticalEngine:RefractMissingIndices', ...
                              'Surface %d (Refract) must have .n1 and .n2 fields.', idx);
                    end
                    n1 = S.n1; n2 = S.n2;
                    % Tangential momentum components are continuous
                    % Normal component changes to satisfy |p| = n
                    % We have p_t = p_in - (p_in·N) N   (tangential part)
                    % New p = p_t + sign(p_in·N) * sqrt( n2^2 - |p_t|^2 ) N
                    p_dot_N = sum(P .* Normal, 1);
                    P_tang = P - p_dot_N .* Normal;
                    pt_sq = sum(P_tang.^2, 1);
                    % Determine sign of normal component: if p_dot_N > 0, ray is entering
                    % (from n1 to n2); if <0, it is exiting. The sign in front of the
                    % square root must match the sign of p_dot_N to keep ray direction.
                    sign_normal = sign(p_dot_N + eps);   % +1 for entering, -1 for exiting
                    pz_new = sign_normal .* sqrt(max(0, n2^2 - pt_sq));
                    P = P_tang + pz_new .* Normal;
                else
                    error('OpticalEngine:UnknownSurfaceType', ...
                          'Surface type must be ''Mirror'' or ''Refract''.');
                end

                % Move to next surface: new starting point is the intersection point,
                % but we reset the local coordinate so that the next surface's vertex
                % is at z = 0. (We already accounted for the distance S.dist.)
                Q = X_int;
                Q(3,:) = 0;      % after interaction, the ray is at the vertex plane of the next surface
            end

            % Return only transverse coordinates and momenta (z is not part of final phase space)
            Q_out = Q(1:2, :);
            P_out = P(1:2, :);
        end

        % -----------------------------------------------------------------
        function [z, grad, normal] = SagAndGrad(x, y, S)
            % SAGANDGRAD  Compute surface sagitta and its gradient at given (x,y)
            %
            %   [z, grad, normal] = OpticalEngine.SagAndGrad(x, y, S)
            %
            %   Inputs:
            %       x, y   : 1×N arrays of lateral coordinates (mm)
            %       S      : surface structure (see class help)
            %   Outputs:
            %       z      : 1×N sagitta values (mm)
            %       grad   : 2×N matrix [dz/dx; dz/dy]
            %       normal : 3×N unit normal vectors (pointing in +z direction by convention)
            %
            %   The surface is defined as:
            %       z = c * r^2 / (1 + sqrt(1 - (1+K)*c^2*r^2)) + sum w * x^m * y^n
            %   where c = 1/R, r^2 = x^2+y^2. If R is 0 or Inf, the spherical term is omitted.

            % Spherical/conic base
            if isinf(S.R) || S.R == 0
                z_base = zeros(size(x));
                dzdx_base = zeros(size(x));
                dzdy_base = zeros(size(x));
            else
                c = 1 / S.R;
                r2 = x.^2 + y.^2;
                % Protect against negative radicand (beyond the conic's domain)
                radicand = 1 - (1 + S.K) * c^2 * r2;
                radicand(radicand < 0) = 0;
                sqrt_term = sqrt(radicand);
                denom = 1 + sqrt_term;
                z_base = c * r2 ./ denom;
                % Gradient of base surface
                % factor = c / (sqrt_term + eps)  but careful at sqrt_term=0
                factor = c ./ (sqrt_term + eps);
                dzdx_base = factor .* x;
                dzdy_base = factor .* y;
            end

            % Add polynomial perturbations (freeform)
            if isfield(S, 'PolyCoef') && ~isempty(S.PolyCoef)
                z_poly = zeros(size(x));
                dzdx_poly = zeros(size(x));
                dzdy_poly = zeros(size(x));
                for k = 1:size(S.PolyCoef,1)
                    m = S.PolyCoef(k,1);
                    n = S.PolyCoef(k,2);
                    w = S.PolyCoef(k,3);
                    term = w * (x.^m) .* (y.^n);
                    z_poly = z_poly + term;
                    if m > 0
                        dzdx_poly = dzdx_poly + m * w * (x.^(m-1)) .* (y.^n);
                    end
                    if n > 0
                        dzdy_poly = dzdy_poly + n * w * (x.^m) .* (y.^(n-1));
                    end
                end
                z = z_base + z_poly;
                dzdx = dzdx_base + dzdx_poly;
                dzdy = dzdy_base + dzdy_poly;
            else
                z = z_base;
                dzdx = dzdx_base;
                dzdy = dzdy_base;
            end

            % Gradient output
            grad = [dzdx; dzdy];

            % Unit normal (pointing generally in +z direction)
            if nargout > 2
                norm_factor = sqrt(dzdx.^2 + dzdy.^2 + 1);
                normal = [-dzdx; -dzdy; ones(size(x))] ./ norm_factor;
            end
        end

        % -----------------------------------------------------------------
        function [z, normal] = Sag(x, y, S)
            % SAG  Compute only sagitta and normal (gradient omitted)
            [z, ~, normal] = OpticalEngine.SagAndGrad(x, y, S);
        end

    end
end