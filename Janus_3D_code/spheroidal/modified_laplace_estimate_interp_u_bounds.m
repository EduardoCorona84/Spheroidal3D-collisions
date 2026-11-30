function [u_bounds, info] = modified_laplace_estimate_interp_u_bounds(u0, a, oblate, mex_opts)
%MODIFIED_LAPLACE_ESTIMATE_INTERP_U_BOUNDS Estimate a safe exterior u-interval.
%
% Uses a source-surface normal shell whose lower/upper physical distances
% are derived from collision_eps and mdist when explicit distances are not
% supplied.

if nargin < 4
    mex_opts = struct();
end
mex_opts = modified_laplace_get_mex_options(mex_opts);

if oblate
    equ_radius = a * sqrt(u0^2 + 1);
else
    equ_radius = a * sqrt(u0^2 - 1);
end
polar_radius = a * u0;
max_radius = max(equ_radius, polar_radius);

if ~isempty(mex_opts.interp_distance_lower)
    d_lower = mex_opts.interp_distance_lower;
elseif ~isempty(mex_opts.collision_eps)
    d_lower = mex_opts.interp_collision_eps_factor * mex_opts.collision_eps;
else
    error(['Need either mex_opts.interp_distance_lower or mex_opts.collision_eps ', ...
        'to estimate interpolation bounds.']);
end

if ~isempty(mex_opts.interp_distance_upper)
    d_upper = mex_opts.interp_distance_upper;
elseif ~isempty(mex_opts.mdist)
    d_upper = mex_opts.interp_mdist_factor * mex_opts.mdist * max_radius;
else
    error(['Need either mex_opts.interp_distance_upper or mex_opts.mdist ', ...
        'to estimate interpolation bounds.']);
end

d_lower = max(0, double(d_lower));
d_upper = double(d_upper);
if ~(isfinite(d_lower) && isfinite(d_upper) && d_upper > d_lower)
    error('Estimated interpolation distances must satisfy d_upper > d_lower >= 0.');
end

p_shell = mex_opts.interp_surface_order;
if isempty(p_shell)
    p_shell = max(32, min(128, round(double(mex_opts.interp_nodes))));
end
num_distance_samples = max(2, round(mex_opts.interp_distance_samples));

if oblate
    X_src = oblate_spheroid_shape(p_shell, u0, a);
else
    X_src = prolate_spheroid_shape(p_shell, u0, a);
end
nu_src = get_norm_vecs(p_shell, u0, oblate);

d_samples = linspace(d_lower, d_upper, num_distance_samples);
u_min = inf;
u_max = -inf;
for kd = 1:numel(d_samples)
    X_shell = X_src + d_samples(kd) .* nu_src;
    S_shell = cart2spheroidal(X_shell, a, oblate);
    u_shell = S_shell(:, 1);
    u_min = min(u_min, min(u_shell));
    u_max = max(u_max, max(u_shell));
end

pad = mex_opts.interp_estimate_pad_abs + ...
    mex_opts.interp_estimate_pad_fraction * max(u_max - u_min, 1);
u_lower_shell = u_min - pad;
u_lower_surface = LOCAL_surface_lower_bound(u0, mex_opts);
u_lower = LOCAL_choose_lower_bound(u_lower_shell, u_lower_surface, mex_opts);
u_bounds = [u_lower, u_max + pad];
if oblate
    u_bounds(1) = max(0, u_bounds(1));
else
    u_bounds(1) = max(1 + 1e-12, u_bounds(1));
end

info = struct( ...
    'distance_bounds', [d_lower, d_upper], ...
    'u_bounds_unpadded', [u_min, u_max], ...
    'u_pad', pad, ...
    'u_lower_shell', u_lower_shell, ...
    'u_lower_surface', u_lower_surface, ...
    'u_lower_mode', char(string(mex_opts.interp_lower_bound_mode)), ...
    'equ_radius', equ_radius, ...
    'polar_radius', polar_radius, ...
    'max_radius', max_radius, ...
    'surface_order', p_shell, ...
    'distance_samples', d_samples);
end

function u_lower = LOCAL_surface_lower_bound(u0, mex_opts)
mode = lower(string(mex_opts.interp_lower_bound_mode));
switch mode
    case "surface_truncate"
        digits = max(0, round(double(mex_opts.interp_surface_lower_trunc_digits)));
        scale = 10 ^ digits;
        u_lower = fix(double(u0) * scale) / scale;
    case "surface"
        u_lower = double(u0);
    case "shell"
        u_lower = NaN;
    otherwise
        error('Unknown interp_lower_bound_mode: %s', mode);
end
end

function u_lower = LOCAL_choose_lower_bound(u_lower_shell, u_lower_surface, mex_opts)
mode = lower(string(mex_opts.interp_lower_bound_mode));
switch mode
    case {"surface_truncate", "surface"}
        u_lower = u_lower_surface;
    case "shell"
        u_lower = u_lower_shell;
    otherwise
        error('Unknown interp_lower_bound_mode: %s', mode);
end
end
