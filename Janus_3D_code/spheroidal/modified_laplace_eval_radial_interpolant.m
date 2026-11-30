function [R1, dR1, R3, dR3] = modified_laplace_eval_radial_interpolant(u, interp)
%MODIFIED_LAPLACE_EVAL_RADIAL_INTERPOLANT Evaluate a cached radial interpolant.

u = u(:);
if isempty(u)
    sp = size(interp.R1_nodes, 2);
    R1 = zeros(0, sp);
    dR1 = zeros(0, sp);
    R3 = zeros(0, sp);
    dR3 = zeros(0, sp);
    return;
end

u_nodes = interp.u_nodes(:);
w = interp.bary_weights(:);
tol = 32 * eps(max(1, max(abs(u_nodes))));

[R1, dR1, R3, dR3] = deal( ...
    zeros(numel(u), size(interp.R1_nodes, 2), 'like', interp.R1_nodes), ...
    zeros(numel(u), size(interp.dR1_nodes, 2), 'like', interp.dR1_nodes), ...
    zeros(numel(u), size(interp.R3_nodes, 2), 'like', interp.R3_nodes), ...
    zeros(numel(u), size(interp.dR3_nodes, 2), 'like', interp.dR3_nodes));

node_hit = false(numel(u), 1);
hit_idx = zeros(numel(u), 1);
for k = 1:numel(u_nodes)
    hit_mask = abs(u - u_nodes(k)) <= tol;
    node_hit(hit_mask) = true;
    hit_idx(hit_mask) = k;
end

if any(node_hit)
    rows = find(node_hit);
    node_rows = hit_idx(node_hit);
    R1(rows, :) = interp.R1_nodes(node_rows, :);
    dR1(rows, :) = interp.dR1_nodes(node_rows, :);
    R3(rows, :) = interp.R3_nodes(node_rows, :);
    dR3(rows, :) = interp.dR3_nodes(node_rows, :);
end

query_mask = ~node_hit;
if any(query_mask)
    uq = u(query_mask);
    D = 1 ./ (uq - u_nodes.');
    denom = D * w;
    R1(query_mask, :) = (D * (interp.R1_nodes .* w)) ./ denom;
    dR1(query_mask, :) = (D * (interp.dR1_nodes .* w)) ./ denom;
    R3(query_mask, :) = (D * (interp.R3_nodes .* w)) ./ denom;
    dR3(query_mask, :) = (D * (interp.dR3_nodes .* w)) ./ denom;
end
end
