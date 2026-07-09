%% 1A. Fan_In_Escape_Endpoints_General.m
function [fanin_lines, debug] = Fan_In_Escape_Endpoints_General(escape_points, wire_width, fan_direction, fan_offset, varargin)
% FAN_IN_ESCAPE_ENDPOINTS_GENERAL
% Routes convex-polygon endpoint vertices into a compact cardinal wire bundle.
%
% INPUTS
%   escape_points  : MATLAB table with variables x and y.
%                    The rows may be unsorted.
%
%   wire_width     : centerline-to-centerline pitch between adjacent wires.
%
%   fan_direction  : cardinal fan direction: 'top', 'right', 'bottom', or 'left'.
%                    This no longer describes endpoint side labels. It only
%                    describes the direction in which the bundle exits.
%
%   fan_offset     : requested distance from the origin endpoint to the bundle
%                    origin, measured in fan_direction. If AutoExpandFanOffset
%                    is true, the effective offset may be increased to give the
%                    outer routing layers enough room.
%
% NAME-VALUE OPTIONS
%   'AutoExpandFanOffset' : true/false. Default true.
%   'Clearance'           : extra keepout distance from the endpoint polygon.
%                           Default wire_width.
%   'Tolerance'           : geometric tolerance. Default 1e-9.
%   'PlotDebug'           : true/false. Default false.
%
% OUTPUTS
%   fanin_lines : table with variables:
%                 x1, y1, x2, y2, route_id, segment_id, order_position
%
%   debug       : struct containing ordered endpoints, accepted route point
%                 arrays, target lanes, status, and failure diagnostics.
%
% ROUTING MODEL
%   1. Infer convex polygon order from unsorted endpoint vertices.
%   2. Pick the fan origin endpoint by probing from the centroid in the
%      requested fan direction and choosing the closest endpoint.
%   3. Start the endpoint order at that origin and proceed counterclockwise.
%   4. Route endpoint 1 straight into the bundle origin.
%   5. Route endpoint 2 and endpoint N to adjacent bundle lanes, then endpoint
%      3 and endpoint N-1 to the next lanes, recursively.
%   6. Candidate routes are accepted only if they do not touch/cross earlier
%      traces and do not enter/touch the polygon after the source endpoint.
%   7. On the first route that cannot be placed, the function returns all
%      accepted routes plus debug.status.success = false.

%% 1B. Parse Options
opts = parse_options(wire_width, varargin{:});

%% 1C. Validate Inputs
if nargin < 4
    error('Fan_In_Escape_Endpoints_General requires escape_points, wire_width, fan_direction, and fan_offset.');
end

if ~istable(escape_points)
    error('escape_points must be a MATLAB table with variables x and y.');
end

required_vars = {'x','y'};
for k = 1:numel(required_vars)
    if ~ismember(required_vars{k}, escape_points.Properties.VariableNames)
        error('escape_points must contain variable "%s".', required_vars{k});
    end
end

if wire_width <= 0
    error('wire_width must be positive.');
end

if fan_offset <= 0
    error('fan_offset must be positive.');
end

fan_direction = lower(strtrim(char(fan_direction)));
valid_dirs = {'top','right','bottom','left'};
if ~ismember(fan_direction, valid_dirs)
    error('fan_direction must be one of: top, right, bottom, left.');
end

%% 1D. Extract Endpoint Vertices
P_original_unsorted = [escape_points.x(:), escape_points.y(:)];
N = size(P_original_unsorted, 1);

if N == 0
    fanin_lines = make_empty_line_table();
    debug = make_empty_debug();
    debug.status.success = true;
    debug.status.reason = 'no_endpoints';
    return;
end

if any(~isfinite(P_original_unsorted), 'all')
    error('escape_points.x and escape_points.y must be finite numeric values.');
end

%% 2A. Infer Convex Polygon Order
[polygon_order, centroid_original] = infer_convex_ccw_order(P_original_unsorted, opts.tol);
P_original_ordered_ccw = P_original_unsorted(polygon_order, :);

%% 2B. Find Fan Origin Endpoint
fan_vec_original = cardinal_vector(fan_direction);
bbox_diag = bounding_box_diagonal(P_original_unsorted);
probe_distance = max([bbox_diag + fan_offset, fan_offset, wire_width]);
probe_point_original = centroid_original + probe_distance * fan_vec_original;

origin_unsorted_index = closest_endpoint_index(P_original_unsorted, probe_point_original, fan_vec_original, centroid_original, opts.tol);
origin_order_position = find(polygon_order == origin_unsorted_index, 1, 'first');

if isempty(origin_order_position)
    error('Internal error: origin endpoint was not found in polygon_order.');
end

ordered_indices_unsorted = circshift_start(polygon_order, origin_order_position);
P_original_ordered = P_original_unsorted(ordered_indices_unsorted, :);

%% 2C. Normalize Coordinates So Fan Direction Becomes +Y
P = normalize_points_to_top_frame(P_original_ordered, fan_direction);
polygon_norm = P;
centroid_norm = normalize_points_to_top_frame(centroid_original, fan_direction);

origin_pt = P(1, :);
origin_x = origin_pt(1);
origin_y = origin_pt(2);

min_x = min(P(:,1));
max_x = max(P(:,1));
min_y = min(P(:,2));
max_y = max(P(:,2));

%% 3A. Assign Recursive Bundle Lanes
lane_info = assign_recursive_lanes(P, origin_x, wire_width, opts.tol);
max_layer = max(lane_info.layer_index);

%% 3B. Define Effective Bundle Origin and Layer Geometry
base_clearance = max(opts.clearance, wire_width);
needed_fan_offset = (max_y - origin_y) + base_clearance + (max_layer + 3) * wire_width;

if opts.auto_expand_fan_offset
    effective_fan_offset = max(fan_offset, needed_fan_offset);
else
    effective_fan_offset = fan_offset;
end

target_y = origin_y + effective_fan_offset;

%% 3C. Assign Side-Local Rail Layers
% The global recursive layer counts outward from the fan origin.
% For side rails, this exaggerates spacing when early routes are top/corner routes.
% This step creates left/right rail layer indices that start at 1 for the first
% actual left/right-side route.

routing_sequence = make_recursive_routing_sequence(N);

source_side = classify_source_sides_for_rail_counting( ...
    P, min_x, max_x, min_y, max_y, lane_info, opts.tol);

lane_info = add_side_local_rail_layers( ...
    lane_info, source_side, routing_sequence);
%% 4A. Initialize Outputs and Debug State
accepted_lines_norm = zeros(0, 4);
accepted_route_ids = zeros(0, 1);
accepted_segment_ids = zeros(0, 1);
accepted_order_positions = zeros(0, 1);
routes_norm = cell(N, 1);
target_points_norm = nan(N, 2);
failure_log = make_empty_failure_log();
%% 4A-1. Initialize Side Rail Usage Counts
% These count only accepted route templates that physically use each rail.
% A 'top' route does not consume left/right/bottom rail capacity.
% Bottom escape rails are split by side so bottom_left and bottom_right do
% not alternate through one shared bottom counter and double their spacing.

rail_counts = struct();
rail_counts.left = 0;
rail_counts.right = 0;
rail_counts.bottom_left = 0;
rail_counts.bottom_right = 0;

status.success = true;
status.reason = 'complete';
status.failed_order_position = [];
status.failed_route_id = [];

%% 4B. Route Endpoints in Recursive Fan-In Order

for seq_i = 1:numel(routing_sequence)
    order_pos = routing_sequence(seq_i);
    route_id = order_pos;

    start_pt = P(order_pos, :);
    lane_x = lane_info.lane_x(order_pos);
    target_pt = [lane_x, target_y];
    target_points_norm(order_pos, :) = target_pt;

    candidate_lines = zeros(0, 4);
    collision_detail = make_empty_collision_detail();

    if order_pos == 1
        pts_candidate = [start_pt; target_pt];
        candidate_name = 'center_straight';
        candidate_ok = true;
        candidate_reason = 'accepted';
    else
        [pts_candidate, candidate_name, candidate_ok, candidate_reason, failure_log] = ...
            find_valid_route_candidate( ...
                start_pt, target_pt, lane_info, order_pos, ...
                polygon_norm, min_x, max_x, min_y, max_y, ...
                target_y, base_clearance, wire_width, rail_counts, ...
                accepted_lines_norm, accepted_route_ids, accepted_segment_ids, accepted_order_positions, ...
                route_id, opts.tol, failure_log);
    end

    if candidate_ok
        pts_candidate = remove_duplicate_points(pts_candidate, opts.tol);
        candidate_lines = polyline_to_lines_matrix(pts_candidate, opts.tol);

        % The center route is also checked against the polygon after its start.
        % This catches undersized fan offsets or invalid origin selection.
        poly_ok = polyline_clear_of_polygon_after_start(pts_candidate, polygon_norm, start_pt, opts.tol);
        [cross_ok, collision_detail] = route_clear_of_existing( ...
            candidate_lines, accepted_lines_norm, accepted_route_ids, accepted_segment_ids, accepted_order_positions, opts.tol);

        if ~poly_ok
            candidate_ok = false;
            candidate_reason = 'candidate_enters_or_touches_polygon';
        elseif ~cross_ok
            candidate_ok = false;
            candidate_reason = 'candidate_touches_or_crosses_existing_trace';
        end
    end

    if ~candidate_ok
        status.success = false;
        status.reason = candidate_reason;
        status.failed_order_position = order_pos;
        status.failed_route_id = route_id;

        failure_log = append_failure_log( ...
            failure_log, order_pos, route_id, candidate_name, candidate_reason, ...
            local_collision_detail_or_empty(candidate_ok, candidate_reason, candidate_lines, collision_detail));
        break;
    end

    candidate_lines = polyline_to_lines_matrix(pts_candidate, opts.tol);
    num_new_segments = size(candidate_lines, 1);

    accepted_lines_norm = [accepted_lines_norm; candidate_lines]; %#ok<AGROW>
    accepted_route_ids = [accepted_route_ids; route_id * ones(num_new_segments, 1)]; %#ok<AGROW>
    accepted_segment_ids = [accepted_segment_ids; (1:num_new_segments).']; %#ok<AGROW>
    accepted_order_positions = [accepted_order_positions; order_pos * ones(num_new_segments, 1)]; %#ok<AGROW>
    routes_norm{order_pos} = pts_candidate;
    rail_counts = update_rail_counts_after_accept(rail_counts, candidate_name);
end

%% 5A. Transform Accepted Lines Back to Original Coordinates
accepted_lines_original = inverse_lines_from_top_frame(accepted_lines_norm, fan_direction);

%% 5B. Build Return Table
if isempty(accepted_lines_original)
    fanin_lines = make_empty_line_table();
else
    fanin_lines = table( ...
        accepted_lines_original(:,1), ...
        accepted_lines_original(:,2), ...
        accepted_lines_original(:,3), ...
        accepted_lines_original(:,4), ...
        accepted_route_ids, ...
        accepted_segment_ids, ...
        accepted_order_positions, ...
        'VariableNames', {'x1','y1','x2','y2','route_id','segment_id','order_position'});
end

%% 5C. Build Debug Struct
routes_original = cell(size(routes_norm));
for k = 1:numel(routes_norm)
    if ~isempty(routes_norm{k})
        routes_original{k} = inverse_points_from_top_frame(routes_norm{k}, fan_direction);
    end
end

target_points_original = inverse_points_from_top_frame(target_points_norm, fan_direction);

lane_points_norm = [lane_info.lane_x, target_y * ones(N,1)];
lane_points_original = inverse_points_from_top_frame(lane_points_norm, fan_direction);

debug = struct();
debug.status = status;
debug.options = opts;
debug.input_points_unsorted = P_original_unsorted;
debug.polygon_order_unsorted_indices = polygon_order;
debug.ordered_indices_unsorted = ordered_indices_unsorted;
debug.ordered_points_original = P_original_ordered;
debug.ordered_points_normalized = P;
debug.centroid_original = centroid_original;
debug.centroid_normalized = centroid_norm;
debug.probe_point_original = probe_point_original;
debug.origin_unsorted_index = origin_unsorted_index;
debug.origin_point_original = P_original_ordered(1,:);
debug.origin_point_normalized = origin_pt;
debug.requested_fan_offset = fan_offset;
debug.effective_fan_offset = effective_fan_offset;
debug.needed_fan_offset = needed_fan_offset;
debug.target_y_normalized = target_y;
debug.lane_info = lane_info;
debug.target_points_original = target_points_original;
debug.target_points_normalized = target_points_norm;
debug.lane_points_original = lane_points_original;
debug.routes_original = routes_original;
debug.routes_normalized = routes_norm;
debug.failure_log = failure_log;
debug.accepted_lines_normalized = accepted_lines_norm;

%% 5D. Optional Debug Plot
if opts.plot_debug
    plot_fanin_debug(P_original_ordered, routes_original, target_points_original, debug);
end

end

%% 6A. Parse Options Helper
function opts = parse_options(wire_width, varargin)

opts = struct();
opts.auto_expand_fan_offset = true;
opts.clearance = wire_width;
opts.tol = 1e-9;
opts.plot_debug = false;

if mod(numel(varargin), 2) ~= 0
    error('Name-value options must appear as name,value pairs.');
end

for k = 1:2:numel(varargin)
    name = lower(strtrim(char(varargin{k})));
    value = varargin{k+1};

    switch name
        case 'autoexpandfanoffset'
            opts.auto_expand_fan_offset = logical(value);
        case 'clearance'
            if value < 0
                error('Clearance must be nonnegative.');
            end
            opts.clearance = value;
        case 'tolerance'
            if value <= 0
                error('Tolerance must be positive.');
            end
            opts.tol = value;
        case 'plotdebug'
            opts.plot_debug = logical(value);
        otherwise
            error('Unknown option "%s".', varargin{k});
    end
end

end

%% 6B. Empty Line Table Helper
function T = make_empty_line_table()

T = table( ...
    zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), ...
    zeros(0,1), zeros(0,1), zeros(0,1), ...
    'VariableNames', {'x1','y1','x2','y2','route_id','segment_id','order_position'});

end

%% 6C. Empty Debug Helper
function debug = make_empty_debug()

debug = struct();
debug.status = struct('success', false, 'reason', 'not_started', 'failed_order_position', [], 'failed_route_id', []);
debug.routes_original = {};
debug.routes_normalized = {};
debug.failure_log = make_empty_failure_log();

end

%% 7A. Infer Convex CCW Order Helper
function [order, centroid] = infer_convex_ccw_order(P, tol)

N = size(P, 1);
centroid = mean(P, 1);

if N <= 2
    order = (1:N).';
    return;
end

angles = atan2(P(:,2) - centroid(2), P(:,1) - centroid(1));
[~, order] = sort(angles, 'ascend');

P_ordered = P(order, :);
area_signed = signed_polygon_area(P_ordered);

if area_signed < -tol
    order = flipud(order);
end

end

%% 7B. Signed Polygon Area Helper
function A = signed_polygon_area(P)

if size(P,1) < 3
    A = 0;
    return;
end

x = P(:,1);
y = P(:,2);
x2 = x([2:end, 1]);
y2 = y([2:end, 1]);
A = 0.5 * sum(x .* y2 - x2 .* y);

end

%% 7C. Circshift Start Helper
function order_out = circshift_start(order_in, start_pos)

order_in = order_in(:);
order_out = [order_in(start_pos:end); order_in(1:start_pos-1)];

end

%% 7D. Cardinal Vector Helper
function v = cardinal_vector(direction)

switch lower(strtrim(char(direction)))
    case 'top'
        v = [0, 1];
    case 'right'
        v = [1, 0];
    case 'bottom'
        v = [0, -1];
    case 'left'
        v = [-1, 0];
    otherwise
        error('Invalid direction.');
end

end

%% 7E. Bounding Box Diagonal Helper
function d = bounding_box_diagonal(P)

if isempty(P)
    d = 0;
    return;
end

span_x = max(P(:,1)) - min(P(:,1));
span_y = max(P(:,2)) - min(P(:,2));
d = hypot(span_x, span_y);

end

%% 7F. Closest Endpoint Helper
function idx = closest_endpoint_index(P, probe_point, fan_vec, centroid, tol)

dist2 = sum((P - probe_point).^2, 2);
min_dist2 = min(dist2);
candidates = find(abs(dist2 - min_dist2) <= max(tol, tol * max(1, min_dist2)));

if numel(candidates) == 1
    idx = candidates;
    return;
end

% Tie-breaker 1: endpoint farthest in the fan direction.
proj = (P(candidates,:) - centroid) * fan_vec(:);
max_proj = max(proj);
candidates = candidates(abs(proj - max_proj) <= max(tol, tol * max(1, abs(max_proj))));

if numel(candidates) == 1
    idx = candidates;
    return;
end

% Tie-breaker 2: endpoint closest to the centroid lateral axis.
fan_vec = fan_vec(:).';
lat_vec = [-fan_vec(2), fan_vec(1)];
lateral = abs((P(candidates,:) - centroid) * lat_vec(:));
[~, local_idx] = min(lateral);
idx = candidates(local_idx);

end

%% 8A. Normalize Points to Top Frame Helper
function P_norm = normalize_points_to_top_frame(P, fan_direction)

if isempty(P)
    P_norm = P;
    return;
end

switch lower(strtrim(char(fan_direction)))
    case 'top'
        P_norm = [P(:,1), P(:,2)];
    case 'right'
        % Rotation that maps original +X to normalized +Y.
        P_norm = [-P(:,2), P(:,1)];
    case 'bottom'
        % Rotation that maps original -Y to normalized +Y.
        P_norm = [-P(:,1), -P(:,2)];
    case 'left'
        % Rotation that maps original -X to normalized +Y.
        P_norm = [P(:,2), -P(:,1)];
    otherwise
        error('Invalid fan_direction.');
end

end

%% 8B. Inverse Points From Top Frame Helper
function P_original = inverse_points_from_top_frame(P_norm, fan_direction)

if isempty(P_norm)
    P_original = P_norm;
    return;
end

switch lower(strtrim(char(fan_direction)))
    case 'top'
        P_original = [P_norm(:,1), P_norm(:,2)];
    case 'right'
        % P_norm = [-y, x]
        P_original = [P_norm(:,2), -P_norm(:,1)];
    case 'bottom'
        % P_norm = [-x, -y]
        P_original = [-P_norm(:,1), -P_norm(:,2)];
    case 'left'
        % P_norm = [y, -x]
        P_original = [-P_norm(:,2), P_norm(:,1)];
    otherwise
        error('Invalid fan_direction.');
end

end

%% 8C. Inverse Lines From Top Frame Helper
function lines_original = inverse_lines_from_top_frame(lines_norm, fan_direction)

if isempty(lines_norm)
    lines_original = lines_norm;
    return;
end

p1 = inverse_points_from_top_frame(lines_norm(:,1:2), fan_direction);
p2 = inverse_points_from_top_frame(lines_norm(:,3:4), fan_direction);
lines_original = [p1, p2];

end

%% 9A. Assign Recursive Lanes Helper
function lane_info = assign_recursive_lanes(P, origin_x, pitch, tol)

N = size(P, 1);
lane_x = nan(N,1);
lane_sign = zeros(N,1);
layer_index = zeros(N,1);
source_pair = zeros(N,1);

lane_x(1) = origin_x;
lane_sign(1) = 0;
layer_index(1) = 0;
source_pair(1) = 0;

if N >= 2
    sign_for_pos2 = sign(P(2,1) - origin_x);
    if abs(P(2,1) - origin_x) <= tol
        sign_for_pos2 = sign(P(2,1) - mean(P(:,1)));
    end
    if sign_for_pos2 == 0
        sign_for_pos2 = 1;
    end

    layer = 1;
    while true
        pos_ccw = 1 + layer;
        pos_cw = N - layer + 1;

        if pos_ccw > pos_cw
            break;
        end

        if pos_ccw == pos_cw
            single_sign = sign(P(pos_ccw,1) - origin_x);
            if single_sign == 0
                single_sign = sign_for_pos2;
            end
            lane_sign(pos_ccw) = single_sign;
            layer_index(pos_ccw) = layer;
            source_pair(pos_ccw) = layer;
            lane_x(pos_ccw) = origin_x + single_sign * layer * pitch;
        else
            lane_sign(pos_ccw) = sign_for_pos2;
            layer_index(pos_ccw) = layer;
            source_pair(pos_ccw) = layer;
            lane_x(pos_ccw) = origin_x + sign_for_pos2 * layer * pitch;

            lane_sign(pos_cw) = -sign_for_pos2;
            layer_index(pos_cw) = layer;
            source_pair(pos_cw) = layer;
            lane_x(pos_cw) = origin_x - sign_for_pos2 * layer * pitch;
        end

        layer = layer + 1;
    end
end

lane_info = struct();
lane_info.lane_x = lane_x;
lane_info.lane_sign = lane_sign;
lane_info.layer_index = layer_index;
lane_info.source_pair = source_pair;
lane_info.pitch = pitch;

end

%% 9B. Make Recursive Routing Sequence Helper
function seq = make_recursive_routing_sequence(N)

if N == 0
    seq = zeros(0,1);
    return;
end

seq = 1;
layer = 1;
while true
    pos_ccw = 1 + layer;
    pos_cw = N - layer + 1;

    if pos_ccw > pos_cw
        break;
    end

    if pos_ccw == pos_cw
        seq = [seq; pos_ccw]; %#ok<AGROW>
    else
        % Route the clockwise side first, then the counterclockwise side.
        % This matches the user's "index n and index 2" recursion.
        seq = [seq; pos_cw; pos_ccw]; %#ok<AGROW>
    end

    layer = layer + 1;
end

end
%% 9C. Classify Source Sides for Rail Counting Helper
function source_side = classify_source_sides_for_rail_counting(P, min_x, max_x, min_y, max_y, lane_info, tol)

N = size(P, 1);
source_side = repmat({''}, N, 1);

for k = 1:N
    if k == 1
        source_side{k} = 'center';
        continue;
    end

    x = P(k, 1);
    y = P(k, 2);

    d_left = abs(x - min_x);
    d_right = abs(x - max_x);
    d_top = abs(y - max_y);
    d_bottom = abs(y - min_y);

    near_left = d_left <= tol;
    near_right = d_right <= tol;
    near_top = d_top <= tol;
    near_bottom = d_bottom <= tol;

    lane_sign = lane_info.lane_sign(k);

    % Corner handling:
    % If an endpoint sits on a corner, classify it by the side of its assigned
    % lane. This makes the first corner-left route become left rail layer 1,
    % and the first corner-right route become right rail layer 1.
    if (near_left || near_right) && (near_top || near_bottom)
        if lane_sign < 0
            source_side{k} = 'left';
        elseif lane_sign > 0
            source_side{k} = 'right';
        else
            source_side{k} = 'top';
        end
        continue;
    end

    % Non-corner side classification by closest bounding-box side.
    [~, idx] = min([d_top, d_right, d_bottom, d_left]);

    switch idx
        case 1
            source_side{k} = 'top';
        case 2
            source_side{k} = 'right';
        case 3
            source_side{k} = 'bottom';
        case 4
            source_side{k} = 'left';
    end
end

end

%% 9D. Add Side-Local Rail Layers Helper
function lane_info = add_side_local_rail_layers(lane_info, source_side, routing_sequence)

N = numel(lane_info.lane_x);

left_rail_layer_index = zeros(N, 1);
right_rail_layer_index = zeros(N, 1);
bottom_rail_layer_index = zeros(N, 1);

left_count = 0;
right_count = 0;
bottom_count = 0;

for seq_i = 1:numel(routing_sequence)
    order_pos = routing_sequence(seq_i);

    switch source_side{order_pos}
        case 'left'
            left_count = left_count + 1;
            left_rail_layer_index(order_pos) = left_count;

        case 'right'
            right_count = right_count + 1;
            right_rail_layer_index(order_pos) = right_count;

        case 'bottom'
            bottom_count = bottom_count + 1;
            bottom_rail_layer_index(order_pos) = bottom_count;
    end
end

% For routes that are not classified as left/right, keep a safe fallback.
% This prevents top/center routes from getting layer 0 if they ever test
% a side candidate.
global_layer = lane_info.layer_index(:);
global_layer(global_layer < 1) = 1;

missing_left = left_rail_layer_index <= 0;
missing_right = right_rail_layer_index <= 0;
missing_bottom = bottom_rail_layer_index <= 0;

left_rail_layer_index(missing_left) = global_layer(missing_left);
right_rail_layer_index(missing_right) = global_layer(missing_right);
bottom_rail_layer_index(missing_bottom) = global_layer(missing_bottom);

lane_info.source_side = source_side;
lane_info.left_rail_layer_index = left_rail_layer_index;
lane_info.right_rail_layer_index = right_rail_layer_index;
lane_info.bottom_rail_layer_index = bottom_rail_layer_index;

end
%% 10A. Find Valid Route Candidate Helper
function [pts_out, candidate_name, candidate_ok, candidate_reason, failure_log] = find_valid_route_candidate( ...
    start_pt, target_pt, lane_info, order_pos, ...
    polygon_norm, min_x, max_x, min_y, max_y, ...
    target_y, base_clearance, pitch, rail_counts, ...
    accepted_lines_norm, accepted_route_ids, accepted_segment_ids, accepted_order_positions, ...
    route_id, tol, failure_log)

%% 10A-0. Read Global Layer and Candidate-Side Preference
global_layer = max(1, lane_info.layer_index(order_pos));
side_sign = lane_info.lane_sign(order_pos);

if side_sign == 0
    side_sign = sign(target_pt(1) - start_pt(1));
    if side_sign == 0
        side_sign = 1;
    end
end

%% 10A-1. Rank Candidate Route Templates Before Testing
% Rail geometry is now computed per candidate template because bottom_left and
% bottom_right consume two independent resources: a bottom rail plus either the
% current left rail or the current right rail. Failed candidates do not consume
% rail capacity; only the accepted template increments rail_counts later.
candidate_specs = ranked_candidate_spec_list( ...
    start_pt, target_pt, side_sign, ...
    min_x, max_x, min_y, max_y, ...
    base_clearance, pitch, global_layer, rail_counts, target_y, tol);

pts_out = zeros(0,2);
candidate_name = '';
candidate_ok = false;
candidate_reason = 'no_candidate_tested';

for c = 1:numel(candidate_specs)
    spec = candidate_specs{c};
    [left_x, right_x, bottom_y, top_y] = candidate_rail_geometry( ...
        spec, min_x, max_x, min_y, max_y, ...
        base_clearance, pitch, global_layer, rail_counts);

    pts = build_candidate_polyline(start_pt, target_pt, spec, left_x, right_x, bottom_y, top_y, target_y);
    pts = remove_duplicate_points(pts, tol);
    lines = polyline_to_lines_matrix(pts, tol);

    poly_ok = polyline_clear_of_polygon_after_start(pts, polygon_norm, start_pt, tol);
    [route_ok, collision_detail] = route_clear_of_existing( ...
        lines, accepted_lines_norm, accepted_route_ids, accepted_segment_ids, accepted_order_positions, tol);

    if poly_ok && route_ok
        pts_out = pts;
        candidate_name = spec;
        candidate_ok = true;
        candidate_reason = 'accepted';
        return;
    end

    if ~poly_ok
        failure_reason = 'candidate_enters_or_touches_polygon';
        failure_detail = make_empty_collision_detail();
    elseif ~route_ok
        failure_reason = 'candidate_touches_or_crosses_existing_trace';
        failure_detail = collision_detail;
    else
        failure_reason = 'candidate_rejected';
        failure_detail = make_empty_collision_detail();
    end

    failure_log = append_failure_log( ...
        failure_log, order_pos, route_id, spec, failure_reason, failure_detail);
end

candidate_name = 'all_candidates_failed';
candidate_reason = 'no_valid_route_candidate';

% accepted_route_ids is intentionally retained in the signature so this helper
% can later report the specific blocking route without changing the API.
%#ok<NASGU>

end

%% 10B. Candidate Spec List Helper
function specs = candidate_spec_list(side_sign)

if side_sign < 0
    specs = {'left', 'top', 'bottom_left', 'bottom_right', 'right'};
else
    specs = {'right', 'top', 'bottom_right', 'bottom_left', 'left'};
end

end
%% 10C. Ranked Candidate Spec List Helper
function specs_ranked = ranked_candidate_spec_list( ...
    start_pt, target_pt, side_sign, ...
    min_x, max_x, min_y, max_y, ...
    base_clearance, pitch, global_layer, rail_counts, target_y, tol)

% RANKED_CANDIDATE_SPEC_LIST orders candidate templates by estimated quality.
%
% The old router used a fixed order:
%   side_sign < 0: left -> top -> bottom_left -> bottom_right -> right
%   side_sign > 0: right -> top -> bottom_right -> bottom_left -> left
%
% That made corner endpoints route sideways first even when a vertical-first
% route was shorter and cleaner. This helper keeps the same candidate set,
% but tries shorter/lower-bend candidates first. Invalid candidates are still
% rejected later by the polygon and trace-intersection checks.

base_specs = candidate_spec_list(side_sign);
num_specs = numel(base_specs);

scores = zeros(num_specs, 1);
original_order = (1:num_specs).';

for i = 1:num_specs
    spec = base_specs{i};

    [left_x, right_x, bottom_y, top_y] = candidate_rail_geometry( ...
        spec, min_x, max_x, min_y, max_y, ...
        base_clearance, pitch, global_layer, rail_counts);

    pts = build_candidate_polyline( ...
        start_pt, target_pt, spec, ...
        left_x, right_x, bottom_y, top_y, target_y);

    pts = remove_duplicate_points(pts, tol);

    route_length = polyline_manhattan_length(pts);
    bend_count = max(0, size(pts, 1) - 2);

    if size(pts, 1) >= 2
        first_step_length = norm(pts(2,:) - pts(1,:), 1);
    else
        first_step_length = 0;
    end

    % Length is the main objective.
    % Bend count breaks near-ties.
    % First-step length discourages unnecessary long sideways launches.
    scores(i) = route_length ...
        + 0.25 * pitch * bend_count ...
        + 0.05 * first_step_length;
end

% Stable ranking: if two candidates have the same score, preserve the old
% candidate order as the tie-breaker.
[~, order] = sortrows([scores, original_order], [1, 2]);

specs_ranked = base_specs(order);

end
%% 10D. Polyline Manhattan Length Helper
function L = polyline_manhattan_length(pts)

if size(pts, 1) < 2
    L = 0;
    return;
end

d = diff(pts, 1, 1);

L = sum(abs(d(:,1)) + abs(d(:,2)));

end
%% 10E. Build Candidate Polyline Helper
function pts = build_candidate_polyline(start_pt, target_pt, spec, left_x, right_x, bottom_y, top_y, target_y)

lane_x = target_pt(1);

switch spec
    case 'left'
        pts = [
            start_pt;
            left_x, start_pt(2);
            left_x, top_y;
            lane_x, top_y;
            lane_x, target_y
        ];

    case 'right'
        pts = [
            start_pt;
            right_x, start_pt(2);
            right_x, top_y;
            lane_x, top_y;
            lane_x, target_y
        ];

    case 'top'
        pts = [
            start_pt;
            start_pt(1), top_y;
            lane_x, top_y;
            lane_x, target_y
        ];

    case 'bottom_left'
        pts = [
            start_pt;
            start_pt(1), bottom_y;
            left_x, bottom_y;
            left_x, top_y;
            lane_x, top_y;
            lane_x, target_y
        ];

    case 'bottom_right'
        pts = [
            start_pt;
            start_pt(1), bottom_y;
            right_x, bottom_y;
            right_x, top_y;
            lane_x, top_y;
            lane_x, target_y
        ];

    otherwise
        error('Unknown candidate spec "%s".', spec);
end

end
%% 10F. Candidate Rail Geometry Helper
function [left_x, right_x, bottom_y, top_y] = candidate_rail_geometry( ...
    spec, min_x, max_x, min_y, max_y, ...
    base_clearance, pitch, global_layer, rail_counts)

[uses_left, uses_right, uses_bottom] = candidate_uses_rails(spec);

% Only candidates that physically use a rail get the next side-local layer.
% Candidates that do not use that rail receive a harmless fallback value.
if uses_left
    left_layer = rail_counts.left + 1;
else
    left_layer = max(1, global_layer);
end

if uses_right
    right_layer = rail_counts.right + 1;
else
    right_layer = max(1, global_layer);
end

% Bottom-left and bottom-right each need their own bottom stack. If both
% sides share rail_counts.bottom, then one side receives layers 1,3,5,...
% while the other receives 2,4,6,..., which makes same-side bottom pitch
% appear doubled.
if strcmp(spec, 'bottom_left')
    bottom_layer = rail_counts.bottom_left + 1;
elseif strcmp(spec, 'bottom_right')
    bottom_layer = rail_counts.bottom_right + 1;
elseif uses_bottom
    % Fallback for future bottom candidates that are not side-specific.
    bottom_layer = max(rail_counts.bottom_left, rail_counts.bottom_right) + 1;
else
    bottom_layer = max(1, global_layer);
end

% Match the side-local left/right convention used by the accepted router.
% Layer 1 is the first physical rail for that side; later accepted uses step
% outward by one pitch. Bottom uses the same convention, but with independent
% left-bottom and right-bottom counters.
left_x = min_x - base_clearance - (left_layer - 2) * pitch;
right_x = max_x + base_clearance + (right_layer - 2) * pitch;
bottom_y = min_y - base_clearance - (bottom_layer - 1) * pitch;

% Top stays global unless you later want a separate top rail counter.
top_y = max_y + base_clearance + global_layer * pitch;

end
%% 10G. Candidate Uses Rails Helper
function [uses_left, uses_right, uses_bottom] = candidate_uses_rails(candidate_name)

switch candidate_name
    case 'left'
        uses_left = true;
        uses_right = false;
        uses_bottom = false;

    case 'right'
        uses_left = false;
        uses_right = true;
        uses_bottom = false;

    case 'top'
        uses_left = false;
        uses_right = false;
        uses_bottom = false;

    case 'bottom_left'
        uses_left = true;
        uses_right = false;
        uses_bottom = true;

    case 'bottom_right'
        uses_left = false;
        uses_right = true;
        uses_bottom = true;

    otherwise
        uses_left = false;
        uses_right = false;
        uses_bottom = false;
end

end
%% 10H. Update Rail Counts After Accepted Route Helper
function rail_counts = update_rail_counts_after_accept(rail_counts, candidate_name)

% UPDATE_RAIL_COUNTS_AFTER_ACCEPT
% Only increments rail counts for rails that the accepted route template
% physically uses.
%
% Important:
%   A corner route that accepts the 'top' template does NOT consume a left
%   or right rail slot. This allows the next actual left/right route to
%   become local rail layer 1.
%
%   Bottom-left and bottom-right are counted separately. This prevents the
%   two bottom-side families from alternating through one shared counter and
%   producing an apparent 2*pitch spacing within each family.

if isempty(candidate_name)
    return;
end

if strcmp(candidate_name, 'center_straight')
    return;
end

[uses_left, uses_right, ~] = candidate_uses_rails(candidate_name);

if uses_left
    rail_counts.left = rail_counts.left + 1;
end

if uses_right
    rail_counts.right = rail_counts.right + 1;
end

switch candidate_name
    case 'bottom_left'
        rail_counts.bottom_left = rail_counts.bottom_left + 1;

    case 'bottom_right'
        rail_counts.bottom_right = rail_counts.bottom_right + 1;
end

end
%% 11A. Remove Duplicate Consecutive Points Helper
function pts_out = remove_duplicate_points(pts_in, tol)

if isempty(pts_in)
    pts_out = pts_in;
    return;
end

keep = true(size(pts_in,1),1);
for k = 2:size(pts_in,1)
    if norm(pts_in(k,:) - pts_in(k-1,:)) <= tol
        keep(k) = false;
    end
end

pts_out = pts_in(keep,:);

end

%% 11B. Polyline to Lines Matrix Helper
function lines = polyline_to_lines_matrix(pts, tol)

if size(pts,1) < 2
    lines = zeros(0,4);
    return;
end

num_segments = size(pts,1) - 1;
lines = zeros(num_segments, 4);

for k = 1:num_segments
    lines(k,:) = [pts(k,1), pts(k,2), pts(k+1,1), pts(k+1,2)];
end

lines = remove_zero_length_lines(lines, tol);

end

%% 11C. Remove Zero-Length Lines Helper
function lines_out = remove_zero_length_lines(lines_in, tol)

if isempty(lines_in)
    lines_out = lines_in;
    return;
end

dx = abs(lines_in(:,1) - lines_in(:,3));
dy = abs(lines_in(:,2) - lines_in(:,4));
keep = dx > tol | dy > tol;
lines_out = lines_in(keep,:);

end

%% 12A. Route Clear of Existing Traces Helper
function [tf, detail] = route_clear_of_existing(candidate_lines, accepted_lines, accepted_route_ids, accepted_segment_ids, accepted_order_positions, tol)

tf = true;
detail = make_empty_collision_detail();

if isempty(candidate_lines) || isempty(accepted_lines)
    return;
end

for a = 1:size(candidate_lines,1)
    for b = 1:size(accepted_lines,1)
        if axis_aligned_segments_touch_or_cross(candidate_lines(a,:), accepted_lines(b,:), tol)
            tf = false;
            detail.candidate_segment_index = a;
            detail.candidate_line_norm = candidate_lines(a,:);
            detail.accepted_line_row = b;
            detail.accepted_line_norm = accepted_lines(b,:);
            detail.accepted_route_id = accepted_route_ids(b);
            detail.accepted_segment_id = accepted_segment_ids(b);
            detail.accepted_order_position = accepted_order_positions(b);
            detail.collision_kind = classify_axis_aligned_collision(candidate_lines(a,:), accepted_lines(b,:), tol);
            return;
        end
    end
end

end


%% 12B. Empty Collision Detail Helper
function detail = make_empty_collision_detail()

detail = struct();
detail.candidate_segment_index = [];
detail.candidate_line_norm = nan(1,4);
detail.accepted_line_row = [];
detail.accepted_line_norm = nan(1,4);
detail.accepted_route_id = [];
detail.accepted_segment_id = [];
detail.accepted_order_position = [];
detail.collision_kind = '';

end

%% 12C. Empty Failure Log Helper
function failure_log = make_empty_failure_log()

failure_log = struct( ...
    'order_position', {}, ...
    'route_id', {}, ...
    'candidate_name', {}, ...
    'reason', {}, ...
    'candidate_segment_index', {}, ...
    'candidate_line_norm', {}, ...
    'accepted_line_row', {}, ...
    'accepted_line_norm', {}, ...
    'accepted_route_id', {}, ...
    'accepted_segment_id', {}, ...
    'accepted_order_position', {}, ...
    'collision_kind', {});

end

%% 12D. Append Failure Log Helper
function failure_log = append_failure_log(failure_log, order_position, route_id, candidate_name, reason, detail)

if nargin < 6 || isempty(detail)
    detail = make_empty_collision_detail();
end

failure_log(end+1).order_position = order_position; %#ok<AGROW>
failure_log(end).route_id = route_id;
failure_log(end).candidate_name = candidate_name;
failure_log(end).reason = reason;
failure_log(end).candidate_segment_index = detail.candidate_segment_index;
failure_log(end).candidate_line_norm = detail.candidate_line_norm;
failure_log(end).accepted_line_row = detail.accepted_line_row;
failure_log(end).accepted_line_norm = detail.accepted_line_norm;
failure_log(end).accepted_route_id = detail.accepted_route_id;
failure_log(end).accepted_segment_id = detail.accepted_segment_id;
failure_log(end).accepted_order_position = detail.accepted_order_position;
failure_log(end).collision_kind = detail.collision_kind;

end

%% 12E. Local Collision Detail Helper
function detail = local_collision_detail_or_empty(candidate_ok, candidate_reason, candidate_lines, collision_detail)

if candidate_ok
    detail = make_empty_collision_detail();
    return;
end

if strcmp(candidate_reason, 'candidate_touches_or_crosses_existing_trace') && ~isempty(candidate_lines)
    detail = collision_detail;
else
    detail = make_empty_collision_detail();
end

end

%% 12F. Classify Axis-Aligned Collision Helper
function kind = classify_axis_aligned_collision(A, B, tol)

A_horizontal = abs(A(2) - A(4)) <= tol;
A_vertical   = abs(A(1) - A(3)) <= tol;
B_horizontal = abs(B(2) - B(4)) <= tol;
B_vertical   = abs(B(1) - B(3)) <= tol;

if A_horizontal && B_horizontal
    kind = 'horizontal_overlap_or_touch';
elseif A_vertical && B_vertical
    kind = 'vertical_overlap_or_touch';
elseif (A_horizontal && B_vertical) || (A_vertical && B_horizontal)
    kind = 'horizontal_vertical_touch_or_cross';
else
    kind = 'generic_segment_intersection';
end

end

%% 12G. Axis-Aligned Segment Touch/Cross Helper
function tf = axis_aligned_segments_touch_or_cross(A, B, tol)

A_horizontal = abs(A(2) - A(4)) <= tol;
A_vertical   = abs(A(1) - A(3)) <= tol;
B_horizontal = abs(B(2) - B(4)) <= tol;
B_vertical   = abs(B(1) - B(3)) <= tol;

if A_horizontal && B_horizontal
    tf = horizontal_segments_touch_or_overlap(A, B, tol);
elseif A_vertical && B_vertical
    tf = vertical_segments_touch_or_overlap(A, B, tol);
elseif A_horizontal && B_vertical
    tf = horizontal_vertical_touch_or_cross(A, B, tol);
elseif A_vertical && B_horizontal
    tf = horizontal_vertical_touch_or_cross(B, A, tol);
else
    % The generated routes should be axis-aligned. Fall back to a general
    % segment intersection test in case a future route builder changes this.
    tf = generic_segments_intersect(A(1:2), A(3:4), B(1:2), B(3:4), tol);
end

end

%% 12H. Horizontal-Horizontal Touch/Overlap Helper
function tf = horizontal_segments_touch_or_overlap(A, B, tol)

if abs(A(2) - B(2)) > tol
    tf = false;
    return;
end

a1 = min(A(1), A(3));
a2 = max(A(1), A(3));
b1 = min(B(1), B(3));
b2 = max(B(1), B(3));

% Touching at one endpoint still counts as collision for different traces.
tf = max(a1, b1) <= min(a2, b2) + tol;

end

%% 12I. Vertical-Vertical Touch/Overlap Helper
function tf = vertical_segments_touch_or_overlap(A, B, tol)

if abs(A(1) - B(1)) > tol
    tf = false;
    return;
end

a1 = min(A(2), A(4));
a2 = max(A(2), A(4));
b1 = min(B(2), B(4));
b2 = max(B(2), B(4));

% Touching at one endpoint still counts as collision for different traces.
tf = max(a1, b1) <= min(a2, b2) + tol;

end

%% 12J. Horizontal-Vertical Touch/Cross Helper
function tf = horizontal_vertical_touch_or_cross(H, V, tol)

hx1 = min(H(1), H(3));
hx2 = max(H(1), H(3));
hy = H(2);

vx = V(1);
vy1 = min(V(2), V(4));
vy2 = max(V(2), V(4));

% Inclusive test: touching endpoints is a collision for different traces.
tf = vx >= hx1 - tol && vx <= hx2 + tol && ...
     hy >= vy1 - tol && hy <= vy2 + tol;

end

%% 13A. Polyline Clear of Polygon After Start Helper
function tf = polyline_clear_of_polygon_after_start(pts, polygon, source_pt, tol)

tf = true;

if size(polygon,1) < 3 || size(pts,1) < 2
    return;
end

for s = 1:size(pts,1)-1
    A = pts(s,:);
    B = pts(s+1,:);

    allow_source_touch = (s == 1);
    if ~segment_clear_of_polygon_after_start(A, B, polygon, source_pt, allow_source_touch, tol)
        tf = false;
        return;
    end
end

end

%% 13B. Segment Clear of Polygon After Start Helper
function tf = segment_clear_of_polygon_after_start(A, B, polygon, source_pt, allow_source_touch, tol)

if norm(A - B) <= tol
    tf = true;
    return;
end

% Check whether the segment intersects any polygon edge at a point other than
% the source endpoint. Boundary contact is treated as invalid.
M = size(polygon,1);
for e = 1:M
    C = polygon(e,:);
    D = polygon(mod(e, M) + 1, :);

    [intersects, kind, points] = segment_intersection_detail(A, B, C, D, tol);
    if ~intersects
        continue;
    end

    if allow_source_touch && intersection_only_at_source(points, source_pt, tol)
        continue;
    end

    % Any other boundary intersection or collinear overlap is forbidden.
    if strcmp(kind, 'point') || strcmp(kind, 'overlap')
        tf = false;
        return;
    end
end

% Midpoint and quarter-point containment checks catch cases where the segment
% starts on the boundary and immediately moves into the convex polygon.
test_t = [0.25, 0.5, 0.75];
for k = 1:numel(test_t)
    Q = A + test_t(k) * (B - A);

    if allow_source_touch && norm(Q - source_pt) <= tol
        continue;
    end

    [in, on] = inpolygon(Q(1), Q(2), polygon(:,1), polygon(:,2));
    if in || on
        tf = false;
        return;
    end
end

tf = true;

end

%% 13C. Segment Intersection Detail Helper
function [intersects, kind, points] = segment_intersection_detail(A, B, C, D, tol)

r = B - A;
s = D - C;
qmp = C - A;
rxs = cross2d(r, s);
qmpxr = cross2d(qmp, r);

points = zeros(0,2);
kind = 'none';
intersects = false;

if abs(rxs) <= tol && abs(qmpxr) <= tol
    % Collinear. Project onto dominant axis to find overlap.
    [overlap_exists, P1, P2] = collinear_overlap_points(A, B, C, D, tol);
    if overlap_exists
        intersects = true;
        if norm(P1 - P2) <= tol
            kind = 'point';
            points = P1;
        else
            kind = 'overlap';
            points = [P1; P2];
        end
    end
    return;
end

if abs(rxs) <= tol && abs(qmpxr) > tol
    return;
end

t = cross2d(qmp, s) / rxs;
u = cross2d(qmp, r) / rxs;

if t >= -tol && t <= 1 + tol && u >= -tol && u <= 1 + tol
    intersects = true;
    kind = 'point';
    points = A + t * r;
end

end

%% 13D. Collinear Overlap Points Helper
function [exists, P1, P2] = collinear_overlap_points(A, B, C, D, tol)

r = B - A;

if abs(r(1)) >= abs(r(2))
    a1 = A(1); a2 = B(1); c1 = C(1); c2 = D(1);
else
    a1 = A(2); a2 = B(2); c1 = C(2); c2 = D(2);
end

amin = min(a1, a2);
amax = max(a1, a2);
cmin = min(c1, c2);
cmax = max(c1, c2);

lo = max(amin, cmin);
hi = min(amax, cmax);

if lo > hi + tol
    exists = false;
    P1 = [nan, nan];
    P2 = [nan, nan];
    return;
end

exists = true;
P1 = point_on_segment_by_dominant_coordinate(A, B, lo);
P2 = point_on_segment_by_dominant_coordinate(A, B, hi);

end

%% 13E. Dominant Coordinate Point Helper
function P = point_on_segment_by_dominant_coordinate(A, B, coord)

r = B - A;

if abs(r(1)) >= abs(r(2))
    if abs(r(1)) < eps
        t = 0;
    else
        t = (coord - A(1)) / r(1);
    end
else
    if abs(r(2)) < eps
        t = 0;
    else
        t = (coord - A(2)) / r(2);
    end
end

P = A + t * r;

end

%% 13F. Intersection Only At Source Helper
function tf = intersection_only_at_source(points, source_pt, tol)

if isempty(points)
    tf = false;
    return;
end

if size(points,1) == 1
    tf = norm(points(1,:) - source_pt) <= tol;
else
    % Overlap with a polygon edge is not allowed, even if one endpoint is the
    % source endpoint.
    tf = false;
end

end

%% 13G. Cross Product 2D Helper
function z = cross2d(a, b)

z = a(1) * b(2) - a(2) * b(1);

end

%% 13H. Generic Segment Intersection Helper
function tf = generic_segments_intersect(A, B, C, D, tol)

[tf, ~, ~] = segment_intersection_detail(A, B, C, D, tol);

end

%% 14A. Plot Fan-In Debug Helper
function plot_fanin_debug(P_ordered, routes_original, target_points_original, debug)

figure;
hold on;
axis equal;
grid on;
box on;

if size(P_ordered,1) >= 3
    plot([P_ordered(:,1); P_ordered(1,1)], [P_ordered(:,2); P_ordered(1,2)], 'k--', 'LineWidth', 1.0);
else
    plot(P_ordered(:,1), P_ordered(:,2), 'ko-', 'LineWidth', 1.0);
end

scatter(P_ordered(:,1), P_ordered(:,2), 50, 'filled');

for k = 1:numel(routes_original)
    pts = routes_original{k};
    if isempty(pts)
        continue;
    end
    plot(pts(:,1), pts(:,2), '-', 'LineWidth', 1.5);
    text(pts(1,1), pts(1,2), sprintf('  %d', k), 'FontSize', 9);
end

valid_targets = all(isfinite(target_points_original), 2);
if any(valid_targets)
    scatter(target_points_original(valid_targets,1), target_points_original(valid_targets,2), 30, 'filled');
end

title(sprintf('Fan-in debug: success=%d, reason=%s', debug.status.success, debug.status.reason), 'Interpreter', 'none');
xlabel('X');
ylabel('Y');
hold off;

end
