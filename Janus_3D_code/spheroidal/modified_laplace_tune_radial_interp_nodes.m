function result = modified_laplace_tune_radial_interp_nodes(p, c, oblate, varargin)
%MODIFIED_LAPLACE_TUNE_RADIAL_INTERP_NODES Choose interp_nodes for a target tolerance.
%
% result = modified_laplace_tune_radial_interp_nodes(p, c, oblate, ...)
%
% This helper repeatedly calls modified_laplace_check_radial_interpolant
% with increasing node counts until the empirical quasi-bound on
% max-relative error falls below the requested target for all radial fields.
%
% Name-value options:
%   'target_rel_tol'      : target max relative error (default 1e-12)
%   'u_bounds'            : explicit [u_lo, u_hi] interval
%   'mex_opts'            : mex options struct
%   'initial_interp_nodes': starting coarse node count (default mex_opts.interp_nodes or 96)
%   'max_interp_nodes'    : maximum coarse node count to try (default 768)
%   'growth_factor'       : node growth factor per step (default 2)
%   'spotcheck_count'     : direct spot checks in each quasi-check (default 16)
%   'safety_factor'       : quasi-bound safety factor (default 10)
%   'relative_floor_fraction': relative error floor (default 1e-13)
%   'verbose'             : print iteration summaries (default true)
%
% Returns:
%   result.converged
%   result.target_rel_tol
%   result.recommended_interp_nodes
%   result.best_report
%   result.history

opts = LOCAL_parse_options(varargin{:});
base_mex_opts = modified_laplace_get_mex_options(opts.mex_opts, p);

if isempty(opts.initial_interp_nodes)
    interp_nodes = round(double(base_mex_opts.interp_nodes));
else
    interp_nodes = round(double(opts.initial_interp_nodes));
end
if interp_nodes < 2
    error('initial_interp_nodes must be at least 2.');
end
if opts.max_interp_nodes < interp_nodes
    error('max_interp_nodes must be at least initial_interp_nodes.');
end
if opts.growth_factor <= 1
    error('growth_factor must be greater than 1.');
end

modified_laplace_build_radial_interpolant('clear');

history = struct([]);
best_report = [];
best_max_rel = inf;
converged = false;
recommended_interp_nodes = NaN;

iteration = 0;
while true
    iteration = iteration + 1;
    report = modified_laplace_check_radial_interpolant( ...
        p, c, oblate, ...
        'u_bounds', opts.u_bounds, ...
        'mex_opts', opts.mex_opts, ...
        'interp_nodes', interp_nodes, ...
        'ref_interp_nodes', 2 * interp_nodes, ...
        'spotcheck_count', opts.spotcheck_count, ...
        'safety_factor', opts.safety_factor, ...
        'relative_floor_fraction', opts.relative_floor_fraction, ...
        'quasi_rel_tol', opts.target_rel_tol, ...
        'target_rel_tol', opts.target_rel_tol, ...
        'ref_rel_tol', opts.target_rel_tol, ...
        'wronskian_rel_tol', opts.target_rel_tol, ...
        'clear_cache', false, ...
        'verbose', opts.verbose);

    [max_rel, worst_field] = LOCAL_worst_quasi_bound(report.quasi_bounds);
    iter_summary = struct( ...
        'iteration', iteration, ...
        'interp_nodes', interp_nodes, ...
        'ref_interp_nodes', report.ref_interp_nodes, ...
        'worst_field', worst_field, ...
        'worst_quasi_max_rel', max_rel, ...
        'report_ok', report.ok, ...
        'report', report);
    if isempty(history)
        history = iter_summary;
    else
        history(end + 1, 1) = iter_summary; %#ok<AGROW>
    end

    if max_rel < best_max_rel
        best_max_rel = max_rel;
        best_report = report;
    end

    if max_rel <= opts.target_rel_tol
        converged = true;
        recommended_interp_nodes = interp_nodes;
        break;
    end

    if interp_nodes >= opts.max_interp_nodes
        break;
    end

    interp_nodes = min(opts.max_interp_nodes, ceil(opts.growth_factor * interp_nodes));
end

result = struct( ...
    'converged', converged, ...
    'target_rel_tol', opts.target_rel_tol, ...
    'recommended_interp_nodes', recommended_interp_nodes, ...
    'best_report', best_report, ...
    'history', history);

if opts.verbose
    if converged
        fprintf('Tolerance tuner: reached target %0.3e with interp_nodes=%d\n', ...
            opts.target_rel_tol, recommended_interp_nodes);
    else
        fprintf('Tolerance tuner: target %0.3e not reached by interp_nodes=%d\n', ...
            opts.target_rel_tol, opts.max_interp_nodes);
    end
end
end

function opts = LOCAL_parse_options(varargin)
opts = struct( ...
    'target_rel_tol', 1e-12, ...
    'u_bounds', [], ...
    'mex_opts', struct(), ...
    'initial_interp_nodes', [], ...
    'max_interp_nodes', 768, ...
    'growth_factor', 2, ...
    'spotcheck_count', 16, ...
    'safety_factor', 10, ...
    'relative_floor_fraction', 1e-13, ...
    'verbose', true);

if mod(numel(varargin), 2) ~= 0
    error('Options must be name-value pairs.');
end

for idx = 1:2:numel(varargin)
    name = lower(string(varargin{idx}));
    value = varargin{idx + 1};
    switch name
        case "target_rel_tol"
            opts.target_rel_tol = double(value);
        case "u_bounds"
            opts.u_bounds = double(value);
        case "mex_opts"
            opts.mex_opts = value;
        case "initial_interp_nodes"
            opts.initial_interp_nodes = double(value);
        case "max_interp_nodes"
            opts.max_interp_nodes = double(value);
        case "growth_factor"
            opts.growth_factor = double(value);
        case "spotcheck_count"
            opts.spotcheck_count = round(double(value));
        case "safety_factor"
            opts.safety_factor = double(value);
        case "relative_floor_fraction"
            opts.relative_floor_fraction = double(value);
        case "verbose"
            opts.verbose = logical(value);
        otherwise
            error('Unknown option: %s', name);
    end
end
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
