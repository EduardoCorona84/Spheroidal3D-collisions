function [R1, dR1, R3, dR3] = modified_laplace_eval_radial_sphwv(p, u, c, oblate, mex_opts)
if nargin < 5 || isempty(mex_opts)
    mex_opts = struct();
end
mex_opts = modified_laplace_get_mex_options(mex_opts, p);

u = u(:);
sp = (p + 1)^2;

if isempty(u)
    [R1, dR1, R3, dR3] = LOCAL_zero_output(0, sp);
    return;
end

if LOCAL_use_piecewise_interp_backend(mex_opts)
    u_bounds = LOCAL_resolve_interp_bounds(u, c, oblate, mex_opts);
    piecewise = modified_laplace_build_piecewise_radial_interpolant(p, c, oblate, u_bounds, mex_opts);
    if mex_opts.interp_piecewise_require_tol && ~piecewise.ok
        accepted = [piecewise.segments.accepted];
        failed_idx = find(~accepted);
        failed_rel = arrayfun(@(segment) ...
            segment.summary.worst_quasi_max_rel, piecewise.segments(failed_idx));
        [worst_rel, local_idx] = max(failed_rel);
        worst_segment = piecewise.segments(failed_idx(local_idx));
        error(['Piecewise radial interpolant failed tolerance %.3e: field=%s, ', ...
            'error=%.3e, segment=[%.17g, %.17g], nodes=%d, precision_bits=%d.'], ...
            mex_opts.interp_piecewise_rel_tol, worst_segment.summary.worst_field, ...
            worst_rel, worst_segment.u_bounds(1), worst_segment.u_bounds(2), ...
            worst_segment.node_count, round(mex_opts.precision_bits));
    end

    inside_mask = (u >= piecewise.u_bounds(1)) & (u <= piecewise.u_bounds(2));
    if any(inside_mask)
        [R1i, dR1i, R3i, dR3i] = modified_laplace_eval_piecewise_radial_interpolant(u(inside_mask), piecewise);
    else
        [R1i, dR1i, R3i, dR3i] = LOCAL_zero_output(0, sp);
    end

    if any(~inside_mask)
        [R1d, dR1d, R3d, dR3d] = LOCAL_eval_direct(p, u(~inside_mask), c, oblate, mex_opts);
    else
        [R1d, dR1d, R3d, dR3d] = LOCAL_zero_output(0, sp);
    end

    [R1, dR1, R3, dR3] = LOCAL_zero_output(numel(u), sp);
    R1(inside_mask, :) = R1i;
    dR1(inside_mask, :) = dR1i;
    R3(inside_mask, :) = R3i;
    dR3(inside_mask, :) = dR3i;
    R1(~inside_mask, :) = R1d;
    dR1(~inside_mask, :) = dR1d;
    R3(~inside_mask, :) = R3d;
    dR3(~inside_mask, :) = dR3d;
    return;
end

if LOCAL_use_interp_backend(mex_opts)
    u_bounds = LOCAL_resolve_interp_bounds(u, c, oblate, mex_opts);
    interp = modified_laplace_build_radial_interpolant(p, c, oblate, u_bounds, mex_opts);

    inside_mask = (u >= interp.u_bounds(1)) & (u <= interp.u_bounds(2));
    if any(inside_mask)
        [R1i, dR1i, R3i, dR3i] = modified_laplace_eval_radial_interpolant(u(inside_mask), interp);
    else
        [R1i, dR1i, R3i, dR3i] = LOCAL_zero_output(0, sp);
    end

    if any(~inside_mask)
        [R1d, dR1d, R3d, dR3d] = LOCAL_eval_direct(p, u(~inside_mask), c, oblate, mex_opts);
    else
        [R1d, dR1d, R3d, dR3d] = LOCAL_zero_output(0, sp);
    end

    [R1, dR1, R3, dR3] = LOCAL_zero_output(numel(u), sp);
    R1(inside_mask, :) = R1i;
    dR1(inside_mask, :) = dR1i;
    R3(inside_mask, :) = R3i;
    dR3(inside_mask, :) = dR3i;
    R1(~inside_mask, :) = R1d;
    dR1(~inside_mask, :) = dR1d;
    R3(~inside_mask, :) = R3d;
    dR3(~inside_mask, :) = dR3d;
    return;
end

[R1, dR1, R3, dR3] = LOCAL_eval_direct(p, u, c, oblate, mex_opts);
end %% END MAIN FUNCTION

function tf = LOCAL_use_interp_backend(mex_opts)
    tf = isfield(mex_opts, 'radial_backend') && strcmpi(string(mex_opts.radial_backend), "interp");
end

function tf = LOCAL_use_piecewise_interp_backend(mex_opts)
    tf = isfield(mex_opts, 'radial_backend') && strcmpi(string(mex_opts.radial_backend), "interp_piecewise");
end

function u_bounds = LOCAL_resolve_interp_bounds(u, c, oblate, mex_opts)
    if ~isempty(mex_opts.interp_u_bounds)
        u_bounds = reshape(double(mex_opts.interp_u_bounds), 1, []);
        if numel(u_bounds) ~= 2 || ~(u_bounds(2) > u_bounds(1))
            error('interp_u_bounds must be a 1x2 interval [u_lo, u_hi].');
        end
        return;
    end

    if ~isempty(mex_opts.interp_source_u0) && ~isempty(mex_opts.interp_source_a) && ...
            (~isempty(mex_opts.collision_eps) || ~isempty(mex_opts.interp_distance_lower)) && ...
            (~isempty(mex_opts.mdist) || ~isempty(mex_opts.interp_distance_upper))
        [u_bounds, ~] = modified_laplace_estimate_interp_u_bounds( ...
            mex_opts.interp_source_u0, mex_opts.interp_source_a, oblate, mex_opts);
        return;
    end

    u_min = min(u);
    u_max = max(u);
    pad = mex_opts.interp_auto_pad_abs + mex_opts.interp_auto_pad_fraction * max(u_max - u_min, 1);
    u_lo = u_min - pad;
    u_hi = u_max + pad;

    if (oblate && u_min < 0) || (~oblate && u_min <= 1)
        error('Invalid padding for interpolation of radial SWF.');
    end
    if oblate
        u_lo = max(u_lo, 0);
    else
        u_lo = max(u_lo, 1 + 1e-12);
    end

    u_bounds = [u_lo, u_hi];
end

function [R1, dR1, R3, dR3] = LOCAL_eval_direct(p, u, c, oblate, mex_opts)
    n_vec = 0:p;
    [u_unique, u_to_unique_idx] = LOCAL_unique_u_grid(u);

    if oblate
        [R1u, R3u, dR1u, dR3u] = obl_radial_r13_pure_imag_mex(n_vec, 'all', real(c), u_unique, mex_opts);
    else
        gamma = abs(imag(c));
        [R1u, R3u, dR1u, dR3u] = pro_radial_r13_pure_imag_mex(n_vec, 'all', gamma, u_unique, mex_opts);
    end

    R1 = R1u(u_to_unique_idx, :);
    dR1 = dR1u(u_to_unique_idx, :);
    R3 = R3u(u_to_unique_idx, :);
    dR3 = dR3u(u_to_unique_idx, :);
end

function [R1, dR1, R3, dR3] = LOCAL_zero_output(N, sp)
    R1 = zeros(N, sp);
    dR1 = zeros(N, sp);
    R3 = zeros(N, sp);
    dR3 = zeros(N, sp);
end

function [u_unique, u_to_unique_idx] = LOCAL_unique_u_grid(u)
    u = u(:);
    if isempty(u)
        u_unique = u;
        u_to_unique_idx = zeros(0, 1);
        return;
    end
    [u_unique, ~, u_to_unique_idx] = uniquetol(u, 1e-12);
end
