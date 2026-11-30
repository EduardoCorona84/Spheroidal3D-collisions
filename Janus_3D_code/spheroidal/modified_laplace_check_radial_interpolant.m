function report = modified_laplace_check_radial_interpolant(p, c, oblate, varargin)
%MODIFIED_LAPLACE_CHECK_RADIAL_INTERPOLANT Quasi-certified radial interpolant check.
%
% report = modified_laplace_check_radial_interpolant(p, c, oblate, ...)
%
% This is not a formal proof. It builds two interpolants on the same
% interval, with N and Nref nodes, and combines:
%   1. dense coarse-vs-refined comparison on an oversampled grid,
%   2. sparse coarse/refined-vs-direct spot checks,
%   3. Wronskian diagnostics for R1/R3 and dR1/dR3.
%
% Name-value options:
%   'u_bounds'               : explicit [u_lo, u_hi] interval
%   'mex_opts'               : mex options struct
%   'interp_nodes'           : coarse node count N
%   'ref_interp_nodes'       : refined node count Nref (default 2*N)
%   'oversample_points'      : dense comparison points (default max(257, 4*Nref+1))
%   'spotcheck_count'        : direct spot checks (default 16)
%   'safety_factor'          : multiplier for empirical quasi-bounds (default 10)
%   'relative_floor_fraction': floor for entrywise relative errors (default 1e-13)
%   'quasi_rel_tol'          : optional tolerance for quasi-bound max_rel checks
%   'target_rel_tol'         : coarse relative tolerance for pass/fail (default 1e-8)
%   'ref_rel_tol'            : refined relative tolerance for pass/fail (default 1e-10)
%   'wronskian_rel_tol'      : Wronskian relative tolerance for pass/fail (default 1e-8)
%   'clear_cache'            : clear interpolant cache before building (default true)
%   'verbose'                : print concise summary (default true)
%
% The returned report struct stores the comparison metrics and a heuristic
% quasi-bound for each field. The bound is empirical, not certified.

opts = LOCAL_parse_options(varargin{:});
base_mex_opts = modified_laplace_get_mex_options(opts.mex_opts, p);

if ~isempty(opts.interp_nodes)
    base_mex_opts.interp_nodes = double(opts.interp_nodes);
end
interp_nodes = round(double(base_mex_opts.interp_nodes));
if interp_nodes < 2
    error('interp_nodes must be at least 2.');
end

if isempty(opts.ref_interp_nodes)
    ref_interp_nodes = 2 * interp_nodes;
else
    ref_interp_nodes = round(double(opts.ref_interp_nodes));
end
if ref_interp_nodes <= interp_nodes
    error('ref_interp_nodes must be larger than interp_nodes.');
end

if isempty(opts.oversample_points)
    oversample_points = max(257, 4 * ref_interp_nodes + 1);
else
    oversample_points = round(double(opts.oversample_points));
end
if oversample_points < 3
    error('oversample_points must be at least 3.');
end

[u_bounds, bounds_source, bounds_info] = LOCAL_resolve_u_bounds(c, oblate, opts, base_mex_opts);

coarse_opts = base_mex_opts;
coarse_opts.radial_backend = 'interp';
coarse_opts.interp_nodes = interp_nodes;
coarse_opts.interp_u_bounds = u_bounds;

ref_opts = base_mex_opts;
ref_opts.radial_backend = 'interp';
ref_opts.interp_nodes = ref_interp_nodes;
ref_opts.interp_u_bounds = u_bounds;

direct_opts = base_mex_opts;
direct_opts.radial_backend = 'direct';

if opts.clear_cache
    modified_laplace_build_radial_interpolant('clear');
end

tstart = tic;
coarse_interp = modified_laplace_build_radial_interpolant(p, c, oblate, u_bounds, coarse_opts);
build_coarse_s = toc(tstart);

tstart = tic;
ref_interp = modified_laplace_build_radial_interpolant(p, c, oblate, u_bounds, ref_opts);
build_ref_s = toc(tstart);

u_dense = LOCAL_cheb_roots_grid(oversample_points, u_bounds);
tstart = tic;
[R1c, dR1c, R3c, dR3c] = modified_laplace_eval_radial_interpolant(u_dense, coarse_interp);
[R1r, dR1r, R3r, dR3r] = modified_laplace_eval_radial_interpolant(u_dense, ref_interp);
eval_dense_s = toc(tstart);

dense = struct();
dense.R1 = LOCAL_compare_arrays(R1c, R1r, u_dense, opts.relative_floor_fraction);
dense.dR1 = LOCAL_compare_arrays(dR1c, dR1r, u_dense, opts.relative_floor_fraction);
dense.R3 = LOCAL_compare_arrays(R3c, R3r, u_dense, opts.relative_floor_fraction);
dense.dR3 = LOCAL_compare_arrays(dR3c, dR3r, u_dense, opts.relative_floor_fraction);

wronskian = struct();
wronskian.dense_coarse = LOCAL_wronskian_metrics(R1c, dR1c, R3c, dR3c, u_dense, c, oblate, opts.relative_floor_fraction);
wronskian.dense_ref = LOCAL_wronskian_metrics(R1r, dR1r, R3r, dR3r, u_dense, c, oblate, opts.relative_floor_fraction);

spot = struct();
spot.timings = struct('eval_interp_seconds', 0, 'eval_direct_seconds', 0);
u_spot = zeros(0, 1);
if opts.spotcheck_count > 0
    u_spot = LOCAL_cheb_roots_grid(opts.spotcheck_count, u_bounds);

    tstart = tic;
    [R1cs, dR1cs, R3cs, dR3cs] = modified_laplace_eval_radial_interpolant(u_spot, coarse_interp);
    [R1rs, dR1rs, R3rs, dR3rs] = modified_laplace_eval_radial_interpolant(u_spot, ref_interp);
    spot.timings.eval_interp_seconds = toc(tstart);

    tstart = tic;
    [R1d, dR1d, R3d, dR3d] = modified_laplace_eval_radial_sphwv(p, u_spot, c, oblate, direct_opts);
    spot.timings.eval_direct_seconds = toc(tstart);

    spot.coarse_vs_direct.R1 = LOCAL_compare_arrays(R1cs, R1d, u_spot, opts.relative_floor_fraction);
    spot.coarse_vs_direct.dR1 = LOCAL_compare_arrays(dR1cs, dR1d, u_spot, opts.relative_floor_fraction);
    spot.coarse_vs_direct.R3 = LOCAL_compare_arrays(R3cs, R3d, u_spot, opts.relative_floor_fraction);
    spot.coarse_vs_direct.dR3 = LOCAL_compare_arrays(dR3cs, dR3d, u_spot, opts.relative_floor_fraction);

    spot.ref_vs_direct.R1 = LOCAL_compare_arrays(R1rs, R1d, u_spot, opts.relative_floor_fraction);
    spot.ref_vs_direct.dR1 = LOCAL_compare_arrays(dR1rs, dR1d, u_spot, opts.relative_floor_fraction);
    spot.ref_vs_direct.R3 = LOCAL_compare_arrays(R3rs, R3d, u_spot, opts.relative_floor_fraction);
    spot.ref_vs_direct.dR3 = LOCAL_compare_arrays(dR3rs, dR3d, u_spot, opts.relative_floor_fraction);

    spot.coarse_vs_ref.R1 = LOCAL_compare_arrays(R1cs, R1rs, u_spot, opts.relative_floor_fraction);
    spot.coarse_vs_ref.dR1 = LOCAL_compare_arrays(dR1cs, dR1rs, u_spot, opts.relative_floor_fraction);
    spot.coarse_vs_ref.R3 = LOCAL_compare_arrays(R3cs, R3rs, u_spot, opts.relative_floor_fraction);
    spot.coarse_vs_ref.dR3 = LOCAL_compare_arrays(dR3cs, dR3rs, u_spot, opts.relative_floor_fraction);

    wronskian.spot_coarse = LOCAL_wronskian_metrics(R1cs, dR1cs, R3cs, dR3cs, u_spot, c, oblate, opts.relative_floor_fraction);
    wronskian.spot_ref = LOCAL_wronskian_metrics(R1rs, dR1rs, R3rs, dR3rs, u_spot, c, oblate, opts.relative_floor_fraction);
    wronskian.spot_direct = LOCAL_wronskian_metrics(R1d, dR1d, R3d, dR3d, u_spot, c, oblate, opts.relative_floor_fraction);
else
    spot.coarse_vs_direct = struct();
    spot.ref_vs_direct = struct();
    spot.coarse_vs_ref = struct();
end

quasi_bounds = struct();
field_names = {'R1', 'dR1', 'R3', 'dR3'};
for k = 1:numel(field_names)
    field_name = field_names{k};
    quasi_bounds.(field_name) = LOCAL_quasi_bound( ...
        dense.(field_name), ...
        LOCAL_get_optional_field(spot, 'coarse_vs_direct', field_name), ...
        opts.safety_factor);
end

thresholds = struct( ...
    'quasi_rel_tol', opts.quasi_rel_tol, ...
    'target_rel_tol', opts.target_rel_tol, ...
    'ref_rel_tol', opts.ref_rel_tol, ...
    'wronskian_rel_tol', opts.wronskian_rel_tol);

pass = LOCAL_pass_flags(dense, spot, wronskian, quasi_bounds, thresholds);
pass_values = struct2cell(pass);
ok = all(cellfun(@(tf) logical(tf) && isscalar(tf), pass_values)) && ...
    all(cellfun(@(tf) logical(tf), pass_values));

report = struct( ...
    'family', LOCAL_family_name(oblate), ...
    'p', p, ...
    'c', c, ...
    'oblate', logical(oblate), ...
    'u_bounds', u_bounds, ...
    'bounds_source', bounds_source, ...
    'bounds_info', bounds_info, ...
    'interp_nodes', interp_nodes, ...
    'ref_interp_nodes', ref_interp_nodes, ...
    'oversample_points', oversample_points, ...
    'spotcheck_count', numel(u_spot), ...
    'safety_factor', opts.safety_factor, ...
    'relative_floor_fraction', opts.relative_floor_fraction, ...
    'thresholds', thresholds, ...
    'timings', struct( ...
        'build_coarse_seconds', build_coarse_s, ...
        'build_ref_seconds', build_ref_s, ...
        'eval_dense_seconds', eval_dense_s, ...
        'spot_eval_interp_seconds', spot.timings.eval_interp_seconds, ...
        'spot_eval_direct_seconds', spot.timings.eval_direct_seconds), ...
    'cache', struct( ...
        'coarse_cache_hit', coarse_interp.cache_hit, ...
        'ref_cache_hit', ref_interp.cache_hit), ...
    'dense', dense, ...
    'spot', rmfield(spot, 'timings'), ...
    'wronskian', wronskian, ...
    'quasi_bounds', quasi_bounds, ...
    'pass', pass, ...
    'ok', ok);

if opts.verbose
    LOCAL_print_summary(report);
end
end

function opts = LOCAL_parse_options(varargin)
opts = struct( ...
    'u_bounds', [], ...
    'mex_opts', struct(), ...
    'interp_nodes', [], ...
    'ref_interp_nodes', [], ...
    'oversample_points', [], ...
    'spotcheck_count', 16, ...
    'safety_factor', 10, ...
    'relative_floor_fraction', 1e-13, ...
    'quasi_rel_tol', [], ...
    'target_rel_tol', 1e-8, ...
    'ref_rel_tol', 1e-10, ...
    'wronskian_rel_tol', 1e-8, ...
    'clear_cache', true, ...
    'verbose', true);

if mod(numel(varargin), 2) ~= 0
    error('Options must be name-value pairs.');
end

for idx = 1:2:numel(varargin)
    name = lower(string(varargin{idx}));
    value = varargin{idx + 1};
    switch name
        case "u_bounds"
            opts.u_bounds = double(value);
        case "mex_opts"
            opts.mex_opts = value;
        case "interp_nodes"
            opts.interp_nodes = double(value);
        case "ref_interp_nodes"
            opts.ref_interp_nodes = double(value);
        case "oversample_points"
            opts.oversample_points = double(value);
        case "spotcheck_count"
            opts.spotcheck_count = round(double(value));
        case "safety_factor"
            opts.safety_factor = double(value);
        case "relative_floor_fraction"
            opts.relative_floor_fraction = double(value);
        case "quasi_rel_tol"
            opts.quasi_rel_tol = double(value);
        case "target_rel_tol"
            opts.target_rel_tol = double(value);
        case "ref_rel_tol"
            opts.ref_rel_tol = double(value);
        case "wronskian_rel_tol"
            opts.wronskian_rel_tol = double(value);
        case "clear_cache"
            opts.clear_cache = logical(value);
        case "verbose"
            opts.verbose = logical(value);
        otherwise
            error('Unknown option: %s', name);
    end
end

if opts.spotcheck_count < 0
    error('spotcheck_count must be nonnegative.');
end
if ~(opts.safety_factor >= 1)
    error('safety_factor must be at least 1.');
end
if ~(opts.relative_floor_fraction > 0)
    error('relative_floor_fraction must be positive.');
end
end

function [u_bounds, source, info] = LOCAL_resolve_u_bounds(c, oblate, opts, mex_opts)
if ~isempty(opts.u_bounds)
    u_bounds = reshape(double(opts.u_bounds), 1, []);
    source = 'explicit';
    info = struct();
elseif ~isempty(mex_opts.interp_u_bounds)
    u_bounds = reshape(double(mex_opts.interp_u_bounds), 1, []);
    source = 'mex_opts.interp_u_bounds';
    info = struct();
elseif ~isempty(mex_opts.interp_source_u0) && ~isempty(mex_opts.interp_source_a) && ...
        (~isempty(mex_opts.collision_eps) || ~isempty(mex_opts.interp_distance_lower)) && ...
        (~isempty(mex_opts.mdist) || ~isempty(mex_opts.interp_distance_upper))
    [u_bounds, info] = modified_laplace_estimate_interp_u_bounds( ...
        mex_opts.interp_source_u0, mex_opts.interp_source_a, oblate, mex_opts);
    source = 'estimated_from_geometry';
else
    error(['Need either explicit u_bounds, mex_opts.interp_u_bounds, or enough geometry metadata ', ...
        'to call modified_laplace_estimate_interp_u_bounds.']);
end

if numel(u_bounds) ~= 2 || ~(u_bounds(2) > u_bounds(1))
    error('Resolved u_bounds must be a valid 1x2 interval.');
end

if oblate
    if ~isreal(c) || ~(real(c) > 0)
        error('Oblate modified-Laplace radial evaluation requires real scalar c > 0.');
    end
else
    if abs(real(c)) > 1e-12
        error('Prolate modified-Laplace radial evaluation requires purely imaginary scalar c.');
    end
    u_bounds(1) = max(1 + 1e-12, u_bounds(1));
end
end

function u = LOCAL_cheb_roots_grid(num_points, u_bounds)
if num_points <= 0
    u = zeros(0, 1);
    return;
end
k = (1:num_points).';
x = cos(pi * (k - 0.5) / num_points);
u = 0.5 * ((u_bounds(2) - u_bounds(1)) * x + (u_bounds(1) + u_bounds(2)));
u = sort(u, 'ascend');
end

function metrics = LOCAL_compare_arrays(A, B, u, rel_floor_fraction)
delta = abs(A - B);
abs_ref = abs(B);
mode_scale = max(abs_ref, [], 1);
scale_floor_by_mode = max(rel_floor_fraction * mode_scale, eps(class(abs_ref)));
scale_floor = max(scale_floor_by_mode);
rel = delta ./ max(abs_ref, scale_floor_by_mode);

[max_abs, idx_abs] = max(delta(:));
[row_abs, col_abs] = ind2sub(size(delta), idx_abs);
[max_rel, idx_rel] = max(rel(:));
[row_rel, col_rel] = ind2sub(size(rel), idx_rel);

metrics = struct( ...
    'max_abs', max_abs, ...
    'rms_abs', sqrt(mean(delta(:).^2)), ...
    'fro_rel', norm(A - B, 'fro') / max(norm(B, 'fro'), scale_floor * sqrt(numel(B))), ...
    'max_rel', max_rel, ...
    'rms_rel', sqrt(mean(rel(:).^2)), ...
    'scale_floor', scale_floor, ...
    'worst_abs', struct( ...
        'u', u(row_abs), ...
        'mode_idx', col_abs, ...
        'interp_value', A(row_abs, col_abs), ...
        'reference_value', B(row_abs, col_abs)), ...
    'worst_rel', struct( ...
        'u', u(row_rel), ...
        'mode_idx', col_rel, ...
        'interp_value', A(row_rel, col_rel), ...
        'reference_value', B(row_rel, col_rel)));
end

function metrics = LOCAL_wronskian_metrics(R1, dR1, R3, dR3, u, c, oblate, rel_floor_fraction)
W = R1 .* dR3 - dR1 .* R3;
Wref = LOCAL_wronskian_target(u, c, oblate);
Wref_mat = repmat(Wref(:), 1, size(W, 2));
metrics = LOCAL_compare_arrays(W, Wref_mat, u, rel_floor_fraction);
metrics.target = Wref(:);
end

function Wref = LOCAL_wronskian_target(u, c, oblate)
u = u(:);
if oblate
    Wref = 1 ./ (real(c) * (u.^2 + 1));
else
    Wref = 1i ./ (c * (u.^2 - 1));
end
end

function bound = LOCAL_quasi_bound(dense_metric, spot_metric, safety_factor)
bound = struct( ...
    'max_abs', safety_factor * max(dense_metric.max_abs, LOCAL_optional_metric(spot_metric, 'max_abs')), ...
    'fro_rel', safety_factor * max(dense_metric.fro_rel, LOCAL_optional_metric(spot_metric, 'fro_rel')), ...
    'max_rel', safety_factor * max(dense_metric.max_rel, LOCAL_optional_metric(spot_metric, 'max_rel')), ...
    'support', struct( ...
        'dense_nested_max_abs', dense_metric.max_abs, ...
        'dense_nested_fro_rel', dense_metric.fro_rel, ...
        'dense_nested_max_rel', dense_metric.max_rel, ...
        'spot_direct_max_abs', LOCAL_optional_metric(spot_metric, 'max_abs'), ...
        'spot_direct_fro_rel', LOCAL_optional_metric(spot_metric, 'fro_rel'), ...
        'spot_direct_max_rel', LOCAL_optional_metric(spot_metric, 'max_rel')));
end

function value = LOCAL_optional_metric(metric, field_name)
if isempty(metric)
    value = 0;
else
    value = metric.(field_name);
end
end

function field = LOCAL_get_optional_field(parent, subfield_name, field_name)
field = [];
if isfield(parent, subfield_name) && isfield(parent.(subfield_name), field_name)
    field = parent.(subfield_name).(field_name);
end
end

function pass = LOCAL_pass_flags(dense, spot, wronskian, quasi_bounds, thresholds)
field_names = {'R1', 'dR1', 'R3', 'dR3'};
pass = struct();
for k = 1:numel(field_names)
    field_name = field_names{k};
    if isempty(thresholds.quasi_rel_tol)
        pass.([field_name '_quasi_bound']) = true;
    else
        pass.([field_name '_quasi_bound']) = ...
            quasi_bounds.(field_name).max_rel <= thresholds.quasi_rel_tol;
    end
    pass.([field_name '_dense_vs_ref']) = LOCAL_metric_pass(dense.(field_name), thresholds.target_rel_tol);

    spot_coarse = LOCAL_get_optional_field(spot, 'coarse_vs_direct', field_name);
    if isempty(spot_coarse)
        pass.([field_name '_spot_vs_direct']) = true;
    else
        pass.([field_name '_spot_vs_direct']) = LOCAL_metric_pass(spot_coarse, thresholds.target_rel_tol);
    end

    spot_ref = LOCAL_get_optional_field(spot, 'ref_vs_direct', field_name);
    if isempty(spot_ref)
        pass.([field_name '_ref_spot_vs_direct']) = true;
    else
        pass.([field_name '_ref_spot_vs_direct']) = LOCAL_metric_pass(spot_ref, thresholds.ref_rel_tol);
    end
end

pass.wronskian_dense_coarse = LOCAL_metric_pass(wronskian.dense_coarse, thresholds.wronskian_rel_tol);
pass.wronskian_dense_ref = LOCAL_metric_pass(wronskian.dense_ref, thresholds.wronskian_rel_tol);
if isfield(wronskian, 'spot_coarse')
    pass.wronskian_spot_coarse = LOCAL_metric_pass(wronskian.spot_coarse, thresholds.wronskian_rel_tol);
    pass.wronskian_spot_ref = LOCAL_metric_pass(wronskian.spot_ref, thresholds.wronskian_rel_tol);
    pass.wronskian_spot_direct = LOCAL_metric_pass(wronskian.spot_direct, thresholds.wronskian_rel_tol);
end
end

function tf = LOCAL_metric_pass(metric, rel_tol)
tf = metric.fro_rel <= rel_tol && metric.max_rel <= rel_tol;
end

function name = LOCAL_family_name(oblate)
if oblate
    name = 'oblate';
else
    name = 'prolate';
end
end

function LOCAL_print_summary(report)
fprintf('Modified-Laplace radial interpolant quasi-check\n');
fprintf('  family=%s p=%d interp_nodes=%d ref_nodes=%d interval=[%.12g, %.12g]\n', ...
    upper(report.family), report.p, report.interp_nodes, report.ref_interp_nodes, ...
    report.u_bounds(1), report.u_bounds(2));
fprintf('  bounds=%s | build coarse %.3fs | build ref %.3fs | dense eval %.3fs\n', ...
    report.bounds_source, report.timings.build_coarse_seconds, ...
    report.timings.build_ref_seconds, report.timings.eval_dense_seconds);
if ~isempty(report.thresholds.quasi_rel_tol)
    fprintf('  quasi target : max_rel <= %0.3e\n', report.thresholds.quasi_rel_tol);
end
if report.spotcheck_count > 0
    fprintf('  spot checks=%d | interp %.3fs | direct %.3fs\n', ...
        report.spotcheck_count, report.timings.spot_eval_interp_seconds, report.timings.spot_eval_direct_seconds);
end

field_names = {'R1', 'dR1', 'R3', 'dR3'};
for k = 1:numel(field_names)
    field_name = field_names{k};
    dense_metric = report.dense.(field_name);
    qbound = report.quasi_bounds.(field_name);
    fprintf('  %-4s dense N-vs-2N: fro_rel=%0.3e max_rel=%0.3e | quasi_bound max_rel=%0.3e\n', ...
        field_name, dense_metric.fro_rel, dense_metric.max_rel, qbound.max_rel);
    if report.spotcheck_count > 0
        spot_metric = report.spot.coarse_vs_direct.(field_name);
        ref_metric = report.spot.ref_vs_direct.(field_name);
        fprintf('       spot coarse-vs-direct: fro_rel=%0.3e max_rel=%0.3e | ref-vs-direct: fro_rel=%0.3e max_rel=%0.3e\n', ...
            spot_metric.fro_rel, spot_metric.max_rel, ref_metric.fro_rel, ref_metric.max_rel);
    end
end

fprintf('  wronskian dense coarse: max_rel=%0.3e | dense ref: max_rel=%0.3e\n', ...
    report.wronskian.dense_coarse.max_rel, report.wronskian.dense_ref.max_rel);
if isfield(report.wronskian, 'spot_direct')
    fprintf('  wronskian spot coarse: max_rel=%0.3e | spot ref: max_rel=%0.3e | spot direct: max_rel=%0.3e\n', ...
        report.wronskian.spot_coarse.max_rel, report.wronskian.spot_ref.max_rel, report.wronskian.spot_direct.max_rel);
end
fprintf('  overall=%s\n', LOCAL_bool_word(report.ok));
end

function word = LOCAL_bool_word(tf)
if tf
    word = 'PASS';
else
    word = 'CHECK';
end
end
