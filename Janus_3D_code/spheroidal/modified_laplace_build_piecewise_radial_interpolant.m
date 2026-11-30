function piecewise = modified_laplace_build_piecewise_radial_interpolant(p, c, oblate, u_bounds, mex_opts)
%MODIFIED_LAPLACE_BUILD_PIECEWISE_RADIAL_INTERPOLANT Build an adaptive piecewise radial interpolant.

persistent piecewise_cache

if nargin >= 1 && ischar(p)
    switch char(p)
        case 'clear'
            piecewise_cache = [];
            piecewise = [];
            return;
        otherwise
            error('Unsupported modified_laplace_build_piecewise_radial_interpolant operation.');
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
if mex_opts.interp_piecewise_use_cache && ~isempty(piecewise_cache)
    match = find(strcmp({piecewise_cache.key}, cache_key), 1);
    if ~isempty(match)
        piecewise = piecewise_cache(match).piecewise;
        piecewise.cache_hit = true;
        return;
    end
end

manual_breaks = LOCAL_resolve_manual_breaks([u_lo, u_hi], mex_opts);
if isempty(manual_breaks)
    [segments, all_ok] = LOCAL_build_interval(p, c, oblate, [u_lo, u_hi], mex_opts, 0);
else
    [segments, all_ok] = LOCAL_build_manual_segments(p, c, oblate, manual_breaks, mex_opts);
end
max_depth = max([segments.depth]);
piecewise = struct( ...
    'p', p, ...
    'c', c, ...
    'oblate', oblate, ...
    'u_bounds', [u_lo, u_hi], ...
    'segments', segments, ...
    'leaf_count', numel(segments), ...
    'max_depth', max_depth, ...
    'cache_key', cache_key, ...
    'cache_hit', false, ...
    'ok', all_ok);

if mex_opts.interp_piecewise_use_cache
    cache_entry = struct('key', cache_key, 'piecewise', piecewise);
    if isempty(piecewise_cache)
        piecewise_cache = cache_entry;
    else
        piecewise_cache(end + 1) = cache_entry;
    end
end

if mex_opts.interp_piecewise_verbose
    fprintf(['Adaptive radial piecewise interpolant: family=%s p=%d nodes=%d ', ...
        'tol=%0.3e leaves=%d max_depth=%d ok=%d\n'], ...
        LOCAL_family_name(oblate), p, round(mex_opts.interp_nodes), ...
        mex_opts.interp_piecewise_rel_tol, piecewise.leaf_count, piecewise.max_depth, piecewise.ok);
end
end

function [segments, all_ok] = LOCAL_build_manual_segments(p, c, oblate, breaks, mex_opts)
segment_count = numel(breaks) - 1;
segment_nodes = LOCAL_resolve_manual_segment_nodes(segment_count, mex_opts);
segments = repmat(LOCAL_manual_leaf_segment_template(), segment_count, 1);

node_blocks = cell(segment_count, 1);
weight_blocks = cell(segment_count, 1);
spot_blocks = cell(segment_count, 1);
all_nodes = [];
all_spots = [];
spot_count = max(0, round(double(mex_opts.interp_piecewise_spotcheck_count)));
for k = 1:segment_count
    seg_bounds = [breaks(k), breaks(k + 1)];
    [u_nodes, weights] = LOCAL_cheb_nodes_and_weights(seg_bounds, segment_nodes(k));
    node_blocks{k} = u_nodes;
    weight_blocks{k} = weights;
    all_nodes = [all_nodes; u_nodes(:)]; %#ok<AGROW>
    if spot_count > 0
        spot_blocks{k} = LOCAL_manual_validation_points(seg_bounds, u_nodes, spot_count);
        all_spots = [all_spots; spot_blocks{k}]; %#ok<AGROW>
    end
end

direct_opts = mex_opts;
direct_opts.radial_backend = 'direct';
[R1_all, dR1_all, R3_all, dR3_all] = ...
    modified_laplace_eval_radial_sphwv(p, [all_nodes; all_spots], c, oblate, direct_opts);
total_node_count = numel(all_nodes);
direct_spot_fields = { ...
    R1_all(total_node_count + 1:end, :), ...
    dR1_all(total_node_count + 1:end, :), ...
    R3_all(total_node_count + 1:end, :), ...
    dR3_all(total_node_count + 1:end, :)};

offset = 0;
for k = 1:segment_count
    node_count = numel(node_blocks{k});
    idx = offset + (1:node_count);
    offset = offset + node_count;
    seg_bounds = [breaks(k), breaks(k + 1)];
    interp = LOCAL_manual_interpolant( ...
        p, c, oblate, seg_bounds, node_blocks{k}, weight_blocks{k}, ...
        R1_all(idx, :), dR1_all(idx, :), R3_all(idx, :), dR3_all(idx, :));
    segments(k) = LOCAL_manual_leaf_segment(seg_bounds, interp, segment_nodes(k));
end
[segments, all_ok] = LOCAL_validate_manual_segments( ...
    segments, spot_blocks, direct_spot_fields, mex_opts);
end

function [segments, all_ok] = LOCAL_validate_manual_segments( ...
        segments, spot_blocks, direct_fields, mex_opts)
spot_count = max(0, round(double(mex_opts.interp_piecewise_spotcheck_count)));
if spot_count == 0
    all_ok = true;
    return;
end

segment_count = numel(segments);
[field_names, field_indices] = LOCAL_validation_fields(mex_opts);

offset = 0;
for k = 1:segment_count
    count = numel(spot_blocks{k});
    idx = offset + (1:count);
    offset = offset + count;
    [R1_interp, dR1_interp, R3_interp, dR3_interp] = ...
        modified_laplace_eval_radial_interpolant(spot_blocks{k}, segments(k).interp);
    interp_fields = {R1_interp, dR1_interp, R3_interp, dR3_interp};

    worst_rel = -inf;
    worst_field = '';
    for j = 1:numel(field_names)
        field_idx = field_indices(j);
        field_rel = LOCAL_modewise_max_relative_error( ...
            interp_fields{field_idx}, direct_fields{field_idx}(idx, :), ...
            mex_opts.interp_piecewise_relative_floor_fraction);
        if field_rel > worst_rel
            worst_rel = field_rel;
            worst_field = field_names{j};
        end
    end

    accepted = isfinite(worst_rel) && worst_rel <= mex_opts.interp_piecewise_rel_tol;
    segments(k).accepted = accepted;
    segments(k).summary.ok = accepted;
    segments(k).summary.worst_field = worst_field;
    segments(k).summary.worst_quasi_max_rel = worst_rel;
    segments(k).summary.wronskian_dense_coarse_max_rel = NaN;
    segments(k).summary.wronskian_dense_ref_max_rel = NaN;
end
all_ok = all([segments.accepted]);
end

function [field_names, field_indices] = LOCAL_validation_fields(mex_opts)
mode = lower(string(mex_opts.interp_piecewise_validation_fields));
if ~isscalar(mode)
    error('interp_piecewise_validation_fields must be "all", "values", or "exterior".');
end
switch mode
    case "all"
        field_names = {'R1', 'dR1', 'R3', 'dR3'};
        field_indices = 1:4;
    case "values"
        field_names = {'R1', 'R3'};
        field_indices = [1, 3];
    case "exterior"
        % Exterior SLP/DLP targets use R3 away from the source surface.
        % All source-surface R1/R3 values and derivatives are evaluated
        % exactly at the inserted u0 Lobatto node.
        field_names = {'R3'};
        field_indices = 3;
    otherwise
        error('interp_piecewise_validation_fields must be "all", "values", or "exterior".');
end
end

function u = LOCAL_manual_validation_points(u_bounds, u_nodes, spot_count)
% Use a root grid whose order differs from the Lobatto interpolation grid,
% then explicitly remove accidental node coincidences.
candidate_count = max(2 * spot_count + 1, 17);
k = (1:candidate_count).';
x = cos(pi * (k - 0.5) / candidate_count);
u_candidates = 0.5 * ((u_bounds(2) - u_bounds(1)) * x + ...
    (u_bounds(1) + u_bounds(2)));
u_candidates = sort(u_candidates, 'ascend');

node_tol = 64 * eps(max(1, max(abs(u_bounds))));
distance_to_node = min(abs(u_candidates - u_nodes(:).'), [], 2);
u_candidates = u_candidates(distance_to_node > node_tol);
if numel(u_candidates) < spot_count
    error('Could not construct enough off-node manual-piecewise validation points.');
end
pick = round(linspace(1, numel(u_candidates), spot_count));
u = u_candidates(pick);
end

function max_rel = LOCAL_modewise_max_relative_error(A, B, rel_floor_fraction)
abs_ref = abs(B);
mode_scale = max(abs_ref, [], 1);
scale_floor = max(rel_floor_fraction * mode_scale, eps(class(abs_ref)));
relative_error = abs(A - B) ./ max(abs_ref, scale_floor);
max_rel = max(relative_error(:));
end

function [u_nodes, weights] = LOCAL_cheb_nodes_and_weights(u_bounds, node_count)
j = (0:node_count).';
x_nodes = cos(pi * j / node_count);
u_nodes = (u_bounds(1) + u_bounds(2)) / 2 + ...
    (u_bounds(2) - u_bounds(1)) / 2 * x_nodes;
weights = (-1) .^ j;
weights([1, end]) = 0.5 * weights([1, end]);
end

function interp = LOCAL_manual_interpolant( ...
        p, c, oblate, u_bounds, u_nodes, weights, R1, dR1, R3, dR3)
interp = struct( ...
    'p', p, ...
    'c', c, ...
    'oblate', oblate, ...
    'u_bounds', u_bounds, ...
    'u_nodes', u_nodes(:), ...
    'bary_weights', weights(:), ...
    'R1_nodes', R1, ...
    'dR1_nodes', dR1, ...
    'R3_nodes', R3, ...
    'dR3_nodes', dR3, ...
    'node_count', numel(u_nodes) - 1, ...
    'cache_key', 'manual-piecewise-batched', ...
    'cache_hit', false);
end

function [segments, all_ok] = LOCAL_build_interval(p, c, oblate, u_bounds, mex_opts, depth)
[report, interval_opts] = LOCAL_best_interval_report(p, c, oblate, u_bounds, mex_opts);
accept = report.ok;

if accept || ~LOCAL_can_split(u_bounds, mex_opts, depth)
    interp = modified_laplace_build_radial_interpolant(p, c, oblate, u_bounds, interval_opts);
    segments = LOCAL_leaf_segment(u_bounds, depth, interp, report, accept, round(interval_opts.interp_nodes));
    all_ok = accept;
    return;
end

split_u = LOCAL_choose_split_point(report, u_bounds, mex_opts);
if ~(isfinite(split_u) && split_u > u_bounds(1) && split_u < u_bounds(2))
    interp = modified_laplace_build_radial_interpolant(p, c, oblate, u_bounds, interval_opts);
    segments = LOCAL_leaf_segment(u_bounds, depth, interp, report, false, round(interval_opts.interp_nodes));
    all_ok = false;
    return;
end

[left_segments, left_ok] = LOCAL_build_interval(p, c, oblate, [u_bounds(1), split_u], mex_opts, depth + 1);
[right_segments, right_ok] = LOCAL_build_interval(p, c, oblate, [split_u, u_bounds(2)], mex_opts, depth + 1);

segments = [left_segments; right_segments];
all_ok = left_ok && right_ok;
end

function [report, best_mex_opts] = LOCAL_best_interval_report(p, c, oblate, u_bounds, mex_opts)
node_values = LOCAL_node_sequence(mex_opts);
best_report = [];
best_mex_opts = mex_opts;
best_max_rel = inf;

for k = 1:numel(node_values)
    trial_opts = mex_opts;
    trial_opts.interp_nodes = node_values(k);
    report = LOCAL_interval_report(p, c, oblate, u_bounds, trial_opts);
    [max_rel, ~] = LOCAL_worst_quasi_bound(report.quasi_bounds);
    if max_rel < best_max_rel
        best_max_rel = max_rel;
        best_report = report;
        best_mex_opts = trial_opts;
    end
    if report.ok
        return;
    end
end

report = best_report;
end

function report = LOCAL_interval_report(p, c, oblate, u_bounds, mex_opts)
ref_interp_nodes = max(round(mex_opts.interp_nodes) + 1, ...
    ceil(mex_opts.interp_piecewise_ref_factor * round(mex_opts.interp_nodes)));
report = modified_laplace_check_radial_interpolant( ...
    p, c, oblate, ...
    'u_bounds', u_bounds, ...
    'mex_opts', mex_opts, ...
    'interp_nodes', round(mex_opts.interp_nodes), ...
    'ref_interp_nodes', ref_interp_nodes, ...
    'spotcheck_count', round(mex_opts.interp_piecewise_spotcheck_count), ...
    'safety_factor', mex_opts.interp_piecewise_safety_factor, ...
    'relative_floor_fraction', mex_opts.interp_piecewise_relative_floor_fraction, ...
    'quasi_rel_tol', mex_opts.interp_piecewise_rel_tol, ...
    'target_rel_tol', mex_opts.interp_piecewise_rel_tol, ...
    'ref_rel_tol', mex_opts.interp_piecewise_rel_tol, ...
    'wronskian_rel_tol', mex_opts.interp_piecewise_rel_tol, ...
    'clear_cache', false, ...
    'verbose', false);
end

function node_values = LOCAL_node_sequence(mex_opts)
base_nodes = round(double(mex_opts.interp_nodes));
max_nodes = mex_opts.interp_piecewise_max_interp_nodes;
if isempty(max_nodes)
    max_nodes = max(base_nodes, 4 * base_nodes);
end
max_nodes = round(double(max_nodes));
growth = double(mex_opts.interp_piecewise_node_growth_factor);
node_values = base_nodes;
while node_values(end) < max_nodes
    next_value = min(max_nodes, max(node_values(end) + 1, ceil(growth * node_values(end))));
    if next_value <= node_values(end)
        break;
    end
    node_values(end + 1) = next_value; %#ok<AGROW>
end
end

function tf = LOCAL_can_split(u_bounds, mex_opts, depth)
width = u_bounds(2) - u_bounds(1);
min_width = max(double(mex_opts.interp_piecewise_min_width), 100 * eps(max(abs(u_bounds))));
tf = depth < round(mex_opts.interp_piecewise_max_depth) && width > min_width;
end

function split_u = LOCAL_choose_split_point(report, u_bounds, mex_opts)
[~, worst_field] = LOCAL_worst_quasi_bound(report.quasi_bounds);
if isempty(worst_field)
    split_u = mean(u_bounds);
    return;
end

split_u = report.dense.(worst_field).worst_rel.u;
if ~isfinite(split_u)
    split_u = mean(u_bounds);
end

width = u_bounds(2) - u_bounds(1);
margin = min(0.45 * width, max(double(mex_opts.interp_piecewise_min_width), ...
    double(mex_opts.interp_piecewise_min_split_fraction) * width));
split_u = min(max(split_u, u_bounds(1) + margin), u_bounds(2) - margin);
end

function segment = LOCAL_leaf_segment(u_bounds, depth, interp, report, accepted, node_count)
[worst_max_rel, worst_field] = LOCAL_worst_quasi_bound(report.quasi_bounds);
segment = struct( ...
    'u_bounds', u_bounds, ...
    'depth', depth, ...
    'node_count', node_count, ...
    'interp', interp, ...
    'accepted', logical(accepted), ...
    'summary', struct( ...
        'ok', report.ok, ...
        'worst_field', worst_field, ...
        'worst_quasi_max_rel', worst_max_rel, ...
        'wronskian_dense_coarse_max_rel', report.wronskian.dense_coarse.max_rel, ...
        'wronskian_dense_ref_max_rel', report.wronskian.dense_ref.max_rel));
end

function segment = LOCAL_manual_leaf_segment(u_bounds, interp, node_count)
segment = LOCAL_manual_leaf_segment_template();
segment.u_bounds = u_bounds;
segment.depth = 0;
segment.node_count = node_count;
segment.interp = interp;
segment.accepted = true;
segment.summary = struct( ...
    'ok', true, ...
    'worst_field', '', ...
    'worst_quasi_max_rel', 0, ...
    'wronskian_dense_coarse_max_rel', 0, ...
    'wronskian_dense_ref_max_rel', 0);
end

function segment = LOCAL_manual_leaf_segment_template()
segment = struct( ...
    'u_bounds', [0, 0], ...
    'depth', 0, ...
    'node_count', 0, ...
    'interp', struct(), ...
    'accepted', false, ...
    'summary', struct( ...
        'ok', false, ...
        'worst_field', '', ...
        'worst_quasi_max_rel', inf, ...
        'wronskian_dense_coarse_max_rel', inf, ...
        'wronskian_dense_ref_max_rel', inf));
end

function [max_rel, worst_field] = LOCAL_worst_quasi_bound(quasi_bounds)
field_names = fieldnames(quasi_bounds);
max_rel = -inf;
worst_field = '';
for k = 1:numel(field_names)
    field_name = field_names{k};
    value = quasi_bounds.(field_name).max_rel;
    if value > max_rel
        max_rel = value;
        worst_field = field_name;
    end
end
end

function cache_key = LOCAL_cache_key(p, c, oblate, u_bounds, mex_opts)
cache_key = sprintf([ ...
    'p=%d|cre=%.17g|cim=%.17g|ob=%d|ulo=%.17g|uhi=%.17g|nodes=%d|tol=%.17g|', ...
    'reff=%.17g|maxnodes=%s|grow=%.17g|spots=%d|safety=%.17g|rfloor=%.17g|fields=%s|depth=%d|minw=%.17g|minfrac=%.17g|', ...
    'req=%d|breaks=%s|segment_nodes=%s|prec=%d|coeffprec=%d|digits=%d|mem=%d'], ...
    p, real(c), imag(c), oblate, u_bounds(1), u_bounds(2), round(mex_opts.interp_nodes), ...
    mex_opts.interp_piecewise_rel_tol, mex_opts.interp_piecewise_ref_factor, ...
    LOCAL_num_or_empty(mex_opts.interp_piecewise_max_interp_nodes), mex_opts.interp_piecewise_node_growth_factor, ...
    round(mex_opts.interp_piecewise_spotcheck_count), mex_opts.interp_piecewise_safety_factor, ...
    mex_opts.interp_piecewise_relative_floor_fraction, ...
    char(lower(string(mex_opts.interp_piecewise_validation_fields))), ...
    round(mex_opts.interp_piecewise_max_depth), ...
    mex_opts.interp_piecewise_min_width, mex_opts.interp_piecewise_min_split_fraction, ...
    mex_opts.interp_piecewise_require_tol, LOCAL_breaks_key(mex_opts.interp_piecewise_breaks), ...
    LOCAL_breaks_key(mex_opts.interp_piecewise_segment_nodes), ...
    round(mex_opts.precision_bits), round(mex_opts.coefficient_precision_bits), ...
    round(mex_opts.output_digits), round(mex_opts.max_memory));
end

function breaks = LOCAL_resolve_manual_breaks(u_bounds, mex_opts)
breaks = mex_opts.interp_piecewise_breaks;
if isempty(breaks)
    breaks = [];
    return;
end

breaks = sort(double(breaks(:).'));
if numel(breaks) < 2 || ~all(isfinite(breaks))
    error('interp_piecewise_breaks must be a finite vector with at least two entries.');
end

tol = 100 * eps(max(abs(u_bounds)));
breaks = breaks(breaks >= u_bounds(1) - tol & breaks <= u_bounds(2) + tol);
if isempty(breaks)
    error('interp_piecewise_breaks does not overlap the requested interval.');
end
if breaks(1) > u_bounds(1) + tol
    breaks = [u_bounds(1), breaks];
else
    breaks(1) = u_bounds(1);
end
if breaks(end) < u_bounds(2) - tol
    breaks = [breaks, u_bounds(2)];
else
    breaks(end) = u_bounds(2);
end
breaks = unique(breaks, 'stable');
if numel(breaks) < 2 || any(diff(breaks) <= 0)
    error('interp_piecewise_breaks must induce at least one strictly positive-width segment.');
end
end

function segment_nodes = LOCAL_resolve_manual_segment_nodes(segment_count, mex_opts)
segment_nodes = mex_opts.interp_piecewise_segment_nodes;
if isempty(segment_nodes)
    segment_nodes = round(double(mex_opts.interp_nodes)) * ones(1, segment_count);
    return;
end

segment_nodes = round(double(segment_nodes(:).'));
if isscalar(segment_nodes)
    segment_nodes = segment_nodes * ones(1, segment_count);
end
if numel(segment_nodes) ~= segment_count
    error(['interp_piecewise_segment_nodes must be empty, scalar, or have one entry ', ...
        'per manual segment.']);
end
if any(~isfinite(segment_nodes)) || any(segment_nodes < 2)
    error('interp_piecewise_segment_nodes entries must be finite integers >= 2.');
end
end

function out = LOCAL_num_or_empty(value)
if isempty(value)
    out = '[]';
else
    out = sprintf('%.17g', double(value));
end
end

function out = LOCAL_breaks_key(value)
if isempty(value)
    out = '[]';
else
    value = double(value(:).');
    out = sprintf('%.17g,', value);
end
end

function name = LOCAL_family_name(oblate)
if oblate
    name = 'oblate';
else
    name = 'prolate';
end
end
