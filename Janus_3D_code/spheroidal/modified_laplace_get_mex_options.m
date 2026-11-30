function opts = modified_laplace_get_mex_options(mex_opts, p)
    if nargin < 1 || isempty(mex_opts)
        mex_opts = struct();
    end

    opts = mex_opts;
    if ~isfield(opts, 'precision_bits') || isempty(opts.precision_bits)
        opts.precision_bits = 128;
    end
    if ~isfield(opts, 'coefficient_precision_bits') || isempty(opts.coefficient_precision_bits)
        opts.coefficient_precision_bits = 0;
    end
    % At p=16 and above the 128-bit prolate evaluator can select inconsistent
    % R2 branches at neighboring u values. Promote runtime precision (not
    % just coefficient precision) before any radial cache key is formed.
    if ~isfield(opts, 'auto_high_order_precision') || isempty(opts.auto_high_order_precision)
        opts.auto_high_order_precision = true;
    end
    if ~isfield(opts, 'high_order_precision_threshold') || isempty(opts.high_order_precision_threshold)
        opts.high_order_precision_threshold = 16;
    end
    if ~isfield(opts, 'high_order_precision_bits') || isempty(opts.high_order_precision_bits)
        opts.high_order_precision_bits = 256;
    end
    if ~isfield(opts, 'output_digits') || isempty(opts.output_digits)
        opts.output_digits = 17;
    end
    if ~isfield(opts, 'max_memory') || isempty(opts.max_memory)
        opts.max_memory = 2000;
    end
    if ~isfield(opts, 'radial_backend') || isempty(opts.radial_backend)
        opts.radial_backend = 'direct';
    end
    if ~isfield(opts, 'interp_nodes') || isempty(opts.interp_nodes)
        opts.interp_nodes = 96;
    end
    if ~isfield(opts, 'interp_u_bounds') || isempty(opts.interp_u_bounds)
        opts.interp_u_bounds = [];
    end
    if ~isfield(opts, 'interp_auto_pad_fraction') || isempty(opts.interp_auto_pad_fraction)
        opts.interp_auto_pad_fraction = 0.05;
    end
    if ~isfield(opts, 'interp_auto_pad_abs') || isempty(opts.interp_auto_pad_abs)
        opts.interp_auto_pad_abs = 1e-10;
    end
    if ~isfield(opts, 'interp_estimate_pad_fraction') || isempty(opts.interp_estimate_pad_fraction)
        opts.interp_estimate_pad_fraction = 1e-3;
    end
    if ~isfield(opts, 'interp_estimate_pad_abs') || isempty(opts.interp_estimate_pad_abs)
        opts.interp_estimate_pad_abs = 1e-10;
    end
    if ~isfield(opts, 'interp_collision_eps_factor') || isempty(opts.interp_collision_eps_factor)
        opts.interp_collision_eps_factor = 0.5;
    end
    if ~isfield(opts, 'interp_mdist_factor') || isempty(opts.interp_mdist_factor)
        opts.interp_mdist_factor = 1.05;
    end
    if ~isfield(opts, 'interp_distance_samples') || isempty(opts.interp_distance_samples)
        opts.interp_distance_samples = 16;
    end
    if ~isfield(opts, 'interp_surface_order') || isempty(opts.interp_surface_order)
        opts.interp_surface_order = [];
    end
    if ~isfield(opts, 'interp_lower_bound_mode') || isempty(opts.interp_lower_bound_mode)
        opts.interp_lower_bound_mode = 'surface_truncate';
    end
    if ~isfield(opts, 'interp_surface_lower_trunc_digits') || isempty(opts.interp_surface_lower_trunc_digits)
        opts.interp_surface_lower_trunc_digits = 3;
    end
    if ~isfield(opts, 'interp_use_cache') || isempty(opts.interp_use_cache)
        opts.interp_use_cache = true;
    end
    if ~isfield(opts, 'interp_piecewise_rel_tol') || isempty(opts.interp_piecewise_rel_tol)
        opts.interp_piecewise_rel_tol = 1e-10;
    end
    if ~isfield(opts, 'interp_piecewise_ref_factor') || isempty(opts.interp_piecewise_ref_factor)
        opts.interp_piecewise_ref_factor = 2;
    end
    if ~isfield(opts, 'interp_piecewise_max_interp_nodes') || isempty(opts.interp_piecewise_max_interp_nodes)
        opts.interp_piecewise_max_interp_nodes = [];
    end
    if ~isfield(opts, 'interp_piecewise_node_growth_factor') || isempty(opts.interp_piecewise_node_growth_factor)
        opts.interp_piecewise_node_growth_factor = 2;
    end
    if ~isfield(opts, 'interp_piecewise_spotcheck_count') || isempty(opts.interp_piecewise_spotcheck_count)
        opts.interp_piecewise_spotcheck_count = 12;
    end
    if ~isfield(opts, 'interp_piecewise_safety_factor') || isempty(opts.interp_piecewise_safety_factor)
        opts.interp_piecewise_safety_factor = 10;
    end
    if ~isfield(opts, 'interp_piecewise_relative_floor_fraction') || isempty(opts.interp_piecewise_relative_floor_fraction)
        opts.interp_piecewise_relative_floor_fraction = 1e-13;
    end
    if ~isfield(opts, 'interp_piecewise_validation_fields') || isempty(opts.interp_piecewise_validation_fields)
        opts.interp_piecewise_validation_fields = 'all';
    end
    if ~isfield(opts, 'interp_piecewise_max_depth') || isempty(opts.interp_piecewise_max_depth)
        opts.interp_piecewise_max_depth = 12;
    end
    if ~isfield(opts, 'interp_piecewise_min_width') || isempty(opts.interp_piecewise_min_width)
        opts.interp_piecewise_min_width = 1e-6;
    end
    if ~isfield(opts, 'interp_piecewise_min_split_fraction') || isempty(opts.interp_piecewise_min_split_fraction)
        opts.interp_piecewise_min_split_fraction = 0.2;
    end
    if ~isfield(opts, 'interp_piecewise_require_tol') || isempty(opts.interp_piecewise_require_tol)
        opts.interp_piecewise_require_tol = false;
    end
    if ~isfield(opts, 'interp_piecewise_use_cache') || isempty(opts.interp_piecewise_use_cache)
        opts.interp_piecewise_use_cache = true;
    end
    if ~isfield(opts, 'interp_piecewise_verbose') || isempty(opts.interp_piecewise_verbose)
        opts.interp_piecewise_verbose = false;
    end
    if ~isfield(opts, 'interp_piecewise_breaks') || isempty(opts.interp_piecewise_breaks)
        opts.interp_piecewise_breaks = [];
    end
    if ~isfield(opts, 'interp_piecewise_segment_nodes') || isempty(opts.interp_piecewise_segment_nodes)
        opts.interp_piecewise_segment_nodes = [];
    end
    if ~isfield(opts, 'collision_eps')
        opts.collision_eps = [];
    end
    if ~isfield(opts, 'mdist')
        opts.mdist = [];
    end
    if ~isfield(opts, 'interp_source_u0')
        opts.interp_source_u0 = [];
    end
    if ~isfield(opts, 'interp_source_a')
        opts.interp_source_a = [];
    end
    if ~isfield(opts, 'interp_distance_lower')
        opts.interp_distance_lower = [];
    end
    if ~isfield(opts, 'interp_distance_upper')
        opts.interp_distance_upper = [];
    end

    if nargin >= 2 && ~isempty(p) && opts.auto_high_order_precision && ...
            p >= opts.high_order_precision_threshold
        opts.precision_bits = max(double(opts.precision_bits), ...
            double(opts.high_order_precision_bits));
        if opts.coefficient_precision_bits > 0
            opts.coefficient_precision_bits = max(double(opts.coefficient_precision_bits), ...
                double(opts.high_order_precision_bits));
        end
    end
end
