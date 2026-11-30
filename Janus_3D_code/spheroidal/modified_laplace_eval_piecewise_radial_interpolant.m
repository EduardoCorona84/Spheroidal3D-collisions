function [R1, dR1, R3, dR3] = modified_laplace_eval_piecewise_radial_interpolant(u, piecewise)
%MODIFIED_LAPLACE_EVAL_PIECEWISE_RADIAL_INTERPOLANT Evaluate an adaptive piecewise radial interpolant.

u = u(:);
if isempty(u)
    sp = size(piecewise.segments(1).interp.R1_nodes, 2);
    R1 = zeros(0, sp);
    dR1 = zeros(0, sp);
    R3 = zeros(0, sp);
    dR3 = zeros(0, sp);
    return;
end

sp = size(piecewise.segments(1).interp.R1_nodes, 2);
[R1, dR1, R3, dR3] = deal( ...
    zeros(numel(u), sp, 'like', piecewise.segments(1).interp.R1_nodes), ...
    zeros(numel(u), sp, 'like', piecewise.segments(1).interp.dR1_nodes), ...
    zeros(numel(u), sp, 'like', piecewise.segments(1).interp.R3_nodes), ...
    zeros(numel(u), sp, 'like', piecewise.segments(1).interp.dR3_nodes));

covered = false(numel(u), 1);
for k = 1:numel(piecewise.segments)
    bounds = piecewise.segments(k).u_bounds;
    if k < numel(piecewise.segments)
        mask = (u >= bounds(1)) & (u < bounds(2));
    else
        mask = (u >= bounds(1)) & (u <= bounds(2));
    end
    if ~any(mask)
        continue;
    end

    [R1k, dR1k, R3k, dR3k] = modified_laplace_eval_radial_interpolant(u(mask), piecewise.segments(k).interp);
    R1(mask, :) = R1k;
    dR1(mask, :) = dR1k;
    R3(mask, :) = R3k;
    dR3(mask, :) = dR3k;
    covered(mask) = true;
end

if any(~covered)
    error('Piecewise interpolant did not cover all query points in the interval.');
end
end
