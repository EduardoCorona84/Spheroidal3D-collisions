function interp = modified_laplace_build_radial_interpolant(p, c, oblate, u_bounds, mex_opts)
%MODIFIED_LAPLACE_BUILD_RADIAL_INTERPOLANT Build a Chebyshev radial interpolant.

persistent interp_cache

if nargin >= 1 && ischar(p)
    switch char(p)
        case 'clear'
            interp_cache = [];
            interp = [];
            return;
        otherwise
            error('Unsupported modified_laplace_build_radial_interpolant operation.');
    end
end

if nargin < 5
    mex_opts = struct();
end
mex_opts = modified_laplace_get_mex_options(mex_opts, p);
u_bounds = reshape(double(u_bounds), 1, []);

if numel(u_bounds) ~= 2 || ~all(isfinite(u_bounds))
    error('u_bounds must be a finite 1x2 interval.');
end
u_lo = min(u_bounds);
u_hi = max(u_bounds);
if ~(u_hi > u_lo)
    error('u_bounds must satisfy u_hi > u_lo.');
end

cache_key = LOCAL_cache_key(p, c, oblate, [u_lo, u_hi], mex_opts);
if mex_opts.interp_use_cache && ~isempty(interp_cache)
    match = find(strcmp({interp_cache.key}, cache_key), 1);
    if ~isempty(match)
        interp = interp_cache(match).interp;
        interp.cache_hit = true;
        return;
    end
end

node_count = round(mex_opts.interp_nodes);
if node_count < 2
    error('interp_nodes must be at least 2.');
end

j = (0:node_count).';
x_nodes = cos(pi * j / node_count);
u_nodes = (u_lo + u_hi) / 2 + (u_hi - u_lo) / 2 * x_nodes;
w = (-1) .^ j;
w([1, end]) = 0.5 * w([1, end]);

[R1_nodes, dR1_nodes, R3_nodes, dR3_nodes] = LOCAL_eval_direct(p, u_nodes, c, oblate, mex_opts);

interp = struct( ...
    'p', p, ...
    'c', c, ...
    'oblate', oblate, ...
    'u_bounds', [u_lo, u_hi], ...
    'u_nodes', u_nodes(:), ...
    'bary_weights', w(:), ...
    'R1_nodes', R1_nodes, ...
    'dR1_nodes', dR1_nodes, ...
    'R3_nodes', R3_nodes, ...
    'dR3_nodes', dR3_nodes, ...
    'node_count', node_count, ...
    'cache_key', cache_key, ...
    'cache_hit', false);

if mex_opts.interp_use_cache
    cache_entry = struct('key', cache_key, 'interp', interp);
    if isempty(interp_cache)
        interp_cache = cache_entry;
    else
        interp_cache(end + 1) = cache_entry;
    end
end
end

function cache_key = LOCAL_cache_key(p, c, oblate, u_bounds, mex_opts)
    cache_key = sprintf( ...
        ['p=%d|cre=%.17g|cim=%.17g|ob=%d|ulo=%.17g|uhi=%.17g|nodes=%d|', ...
        'prec=%d|coeffprec=%d|digits=%d|mem=%d'], ...
        p, real(c), imag(c), oblate, u_bounds(1), u_bounds(2), round(mex_opts.interp_nodes), ...
        round(mex_opts.precision_bits), round(mex_opts.coefficient_precision_bits), ...
        round(mex_opts.output_digits), round(mex_opts.max_memory));
end

function [R1, dR1, R3, dR3] = LOCAL_eval_direct(p, u, c, oblate, mex_opts)
    n_vec = 0:p;
    [u_unique, u_to_unique_idx] = LOCAL_unique_u_grid(u);

    if oblate
        if ~isreal(c) || ~(real(c) > 0)
            error('Oblate sphwv radial evaluation requires real scalar c > 0.');
        end
        [R1u, R3u, dR1u, dR3u] = obl_radial_r13_pure_imag_mex(n_vec, 'all', real(c), u_unique, mex_opts);
    else
        if abs(real(c)) > 1e-12
            error('Prolate sphwv radial evaluation requires purely imaginary scalar c.');
        end
        gamma = abs(imag(c));
        [R1u, R3u, dR1u, dR3u] = pro_radial_r13_pure_imag_mex(n_vec, 'all', gamma, u_unique, mex_opts);
    end

    R1 = R1u(u_to_unique_idx, :);
    dR1 = dR1u(u_to_unique_idx, :);
    R3 = R3u(u_to_unique_idx, :);
    dR3 = dR3u(u_to_unique_idx, :);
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
