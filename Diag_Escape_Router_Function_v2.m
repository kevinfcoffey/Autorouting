function [grid_points, route_lines, escape_points] = Diag_Escape_Router_Function_v2(n, wire_width, orth_spacing)
%% 1A. Function Purpose
% DIAG_ESCAPE_ROUTER_FUNCTION routes an n-by-n square pad grid to the
% outside boundary using the existing min-cost max-flow escape router.
%
% Inputs:
%   n            - number of pads per grid side
%   wire_width   - trace width, in um
%   orth_spacing - free space between neighboring pads, in um
%
% Outputs:
%   grid_points  - table with variables x, y for pad-center coordinates
%   route_lines    - table with variables x1, y1, x2, y2 for routed segments
%   escape_points - table with variables x, y for outer escape endpoints
%
% Notes:
%   1. This function does not plot anything.
%   2. mcmf_mex must already be compiled and visible on the MATLAB path.
%   3. orth_spacing is treated as free space between pads.
%   4. pad_pitch = wire_width + orth_spacing is used for physical geometry.

%% 1B. Input Validation
narginchk(3, 3);
validateattributes(n, {'numeric'}, {'scalar', 'integer', '>=', 2}, mfilename, 'n', 1);
validateattributes(wire_width, {'numeric'}, {'scalar', 'positive'}, mfilename, 'wire_width', 2);
validateattributes(orth_spacing, {'numeric'}, {'scalar', 'positive'}, mfilename, 'orth_spacing', 3);

%% 1C. Derived Geometry and Routing Capacities
pad_pitch = wire_width + orth_spacing;

ocap = floor(orth_spacing / wire_width); % wires that can pass through free pad-to-pad space
dcap = floor(sqrt(2) * (ocap + 1) - 1);
pericap = floor(ocap / 2);
ccap = dcap - 2 * pericap;

if ocap < 1
    error('Diag_Escape_Router_Function:InvalidSpacing', ...
        'orth_spacing must be at least wire_width for this routing capacity model.');
end

if ccap < 0
    error('Diag_Escape_Router_Function:InvalidCenterCapacity', ...
        'Computed center capacity is negative. Increase orth_spacing or decrease wire_width.');
end

%% 2A. Generate Grid Coordinates
[grid_coord_x, grid_coord_y] = meshgrid( ...
    0:pad_pitch:(n - 1) * pad_pitch, ...
    0:pad_pitch:(n - 1) * pad_pitch ...
);

grid_list_x = reshape(grid_coord_x.', [], 1);
grid_list_y = flip(reshape(grid_coord_y.', [], 1));

%% 2B. Package Grid Points as Table
grid_points = table(grid_list_x, grid_list_y, ...
    'VariableNames', {'x', 'y'} ...
);
grid_points.Properties.VariableUnits = {'um', 'um'};

%% 2C. Grid Boundary Coordinates
[near_x, far_x, near_y, far_y] = deal( ...
    grid_list_x(1), ...
    grid_list_x(end), ...
    grid_list_y(1), ...
    grid_list_y(end) ...
);

%% 3A. Generate Graph Node Sets
% Note: if the graph has no solution, the MEX solver may not return.
pin_nodes = 1:n^2;
total_pins = length(pin_nodes);
tile_nodes = total_pins + 1:total_pins + (n - 1)^2 * 6;

%% 3B. Initialize Graph Storage
% nodes_list columns:
%   1: node number
%   2: arc endpoints
%   3: capacities
%   4: costs
%   5: supply
nodes_list = cell(total_pins + length(tile_nodes) + 1, 5);
sink = tile_nodes(end) + 1; % super sink

nodes_list{sink, 5} = -total_pins;
nodes_list{sink, 1} = sink;

nz_cost_array = zeros((n - 2)^2 * 8 + 4 * n - 4, 1);
nz_cost_ix = 1;

%% 3C. Add Pin Nodes and Pin Arcs
for pin_n = pin_nodes
    row = ceil(pin_n / n);
    col = mod((pin_n - 1), n) + 1;

    if any([row, col, row, col] == [1, n, n, 1])
        nodes_list(pin_n, 1:5) = [ ...
            {pin_n}, ...       % node number
            {sink}, ...        % arc heads
            {1}, ...           % capacity
            {1}, ...           % cost
            {1} ...            % supply
        ];

        nz_cost_array(nz_cost_ix, 1:2) = [pin_n, sink];
        nz_cost_ix = nz_cost_ix + 1;
        continue;
    end

    [pin_arc_NW, pin_arc_NE, pin_arc_SE, pin_arc_SW] = deal( ...
        (pin_n - row) * 6 + total_pins - 5 - (4 + (n - 2) * 6), ...
        (pin_n - row) * 6 + total_pins + 2 - (4 + (n - 2) * 6), ...
        (pin_n - row) * 6 + total_pins + 1, ...
        (pin_n - row) * 6 + total_pins - 4 ...
    );

    pin_adj_arr = [pin_arc_NW, pin_arc_NE, pin_arc_SE, pin_arc_SW];

    for pin_adj_ix = pin_adj_arr
        nz_cost_array(nz_cost_ix, 1:2) = [pin_n, pin_adj_ix];
    end
    nz_cost_ix = nz_cost_ix + 4;

    nodes_list(pin_n, 1:5) = [ ...
        {pin_n}, ...                         % node number
        {pin_adj_arr}, ...                   % arc heads
        {ones(1, length(pin_adj_arr))}, ...  % capacity
        {ones(1, length(pin_adj_arr))}, ...  % cost
        {1} ...                              % supply
    ];
end

%% 3D. Add Tile Nodes and Tile Arcs
for tile_ix = 1:(n - 1)^2
    temp1 = (tile_ix - 1) * 6 + total_pins + (1:6);
    [tile_N_n, tile_E_n, tile_S_n, tile_W_n, tile_CL_n, tile_CU_n] = deal( ...
        temp1(1), temp1(2), temp1(3), temp1(4), temp1(5), temp1(6) ...
    );

    [tile_arc_N_S, tile_arc_S_N, tile_arc_W_E, tile_arc_E_W] = deal( ...
        tile_N_n - (4 + (n - 2) * 6), ...
        tile_S_n + (4 + (n - 2) * 6), ...
        tile_W_n - 8, ...
        tile_E_n + 8 ...
    );

    tile_list_arr = [tile_N_n, tile_E_n, tile_S_n, tile_W_n, tile_CL_n, tile_CU_n];
    tile_adj_arr = [tile_arc_N_S, tile_arc_E_W, tile_arc_S_N, tile_arc_W_E];

    %% 3E. Prevent Invalid Adjacent-Tile Wrapping
    tile_row_W_E = ceil((tile_W_n - total_pins) / (6 * (n - 1))) - ...
        ceil((tile_arc_W_E - total_pins) / (6 * (n - 1)));
    tile_row_E_W = ceil((tile_E_n - total_pins) / (6 * (n - 1))) - ...
        ceil((tile_arc_E_W - total_pins) / (6 * (n - 1)));

    if any(~ismember(tile_adj_arr, tile_nodes(1:end - 1))) || any([tile_row_W_E, tile_row_E_W] ~= 0)
        tile_adj_arr(~ismember(tile_adj_arr, tile_nodes(1:end - 1))) = sink;

        if tile_row_W_E ~= 0
            tile_adj_arr(4) = sink;
        elseif tile_row_E_W ~= 0
            tile_adj_arr(2) = sink;
        end
    end

    %% 3F. Write Tile Node Records
    for i = tile_list_arr
        switch i
            case tile_N_n
                nodes_list(i, 1:5) = [ ...
                    {i}, ...
                    {[tile_E_n, tile_W_n, tile_CL_n, tile_adj_arr(1)]}, ...
                    {[pericap, pericap, total_pins, ocap]}, ...
                    {[0, 0, 0, 1]}, ...
                    {0} ...
                ];
                nz_cost_array(nz_cost_ix, 1:2) = [i, tile_adj_arr(1)];
                nz_cost_ix = nz_cost_ix + 1;

            case tile_E_n
                nodes_list(i, 1:5) = [ ...
                    {i}, ...
                    {[tile_N_n, tile_S_n, tile_CL_n, tile_adj_arr(2)]}, ...
                    {[pericap, pericap, total_pins, ocap]}, ...
                    {[0, 0, 0, 1]}, ...
                    {0} ...
                ];
                nz_cost_array(nz_cost_ix, 1:2) = [i, tile_adj_arr(2)];
                nz_cost_ix = nz_cost_ix + 1;

            case tile_S_n
                nodes_list(i, 1:5) = [ ...
                    {i}, ...
                    {[tile_E_n, tile_W_n, tile_CL_n, tile_adj_arr(3)]}, ...
                    {[pericap, pericap, total_pins, ocap]}, ...
                    {[0, 0, 0, 1]}, ...
                    {0} ...
                ];
                nz_cost_array(nz_cost_ix, 1:2) = [i, tile_adj_arr(3)];
                nz_cost_ix = nz_cost_ix + 1;

            case tile_W_n
                nodes_list(i, 1:5) = [ ...
                    {i}, ...
                    {[tile_N_n, tile_S_n, tile_CL_n, tile_adj_arr(4)]}, ...
                    {[pericap, pericap, total_pins, ocap]}, ...
                    {[0, 0, 0, 1]}, ...
                    {0} ...
                ];
                nz_cost_array(nz_cost_ix, 1:2) = [i, tile_adj_arr(4)];
                nz_cost_ix = nz_cost_ix + 1;

            case tile_CL_n
                nodes_list(i, 1:5) = [ ...
                    {i}, ...
                    {tile_CU_n}, ...
                    {ccap}, ...
                    {0}, ...
                    {0} ...
                ];

            case tile_CU_n
                nodes_list(i, 1:5) = [ ...
                    {i}, ...
                    {tile_list_arr(1:4)}, ...
                    {total_pins * ones(1, 4)}, ...
                    {zeros(1, 4)}, ...
                    {0} ...
                ];
        end
    end
end

%% 4A. Count Graph Arcs
num_arcs = 0;
num_nodes = size(nodes_list, 1);

for i = [pin_nodes, tile_nodes]
    num_arcs = length(nodes_list{i, 2}) + num_arcs;
end

%% 5A. Verify MEX Solver Is Available
if exist('mcmf_mex', 'file') ~= 3 && exist('mcmf_mex', 'file') ~= 2
    error('Diag_Escape_Router_Function:MissingMexSolver', ...
        ['mcmf_mex is not compiled or not on the MATLAB path. ', ...
         'Compile mcmf_mex.cpp manually before calling this function.']);
end

%% 5B. Run Min-Cost Max-Flow Solver
routed_arc_list = mcmf_mex(nodes_list, num_nodes, num_arcs);

%% 6A. Preprocess Routed Arc List
% Remove arcs with no wires.
routed_arc_list = routed_arc_list(routed_arc_list(:, 3) ~= 0, :);

% Remove zero-cost arcs. This preserves the original script behavior.
routed_arc_list(any(~ismember(routed_arc_list(:, 1:2), nz_cost_array), 2), :) = [];

sink_arc_list = routed_arc_list((routed_arc_list(:, 2) == sink), :);

%% 6B. Initialize Physical Route and Escape-Endpoint Storage
route_line_rows = zeros(0, 4); % [x1, y1, x2, y2]
escape_point_rows = zeros(0, 2); % [x, y] at the outer end of each escape segment

%% 6C. Append Direct Boundary Pin Escape Segments Once
% Boundary pins are connected directly to the sink in section 3C.
% In the previous version these pins were rediscovered inside each adjacent
% tile during section 8A, so one physical boundary pin could be appended
% more than once. Collect them once here instead.
direct_sink_pins = sink_arc_list(ismember(sink_arc_list(:, 1), pin_nodes), 1);
direct_sink_pins = unique(direct_sink_pins, 'stable');

for k = 1:numel(direct_sink_pins)
    pin_id = direct_sink_pins(k);
    x = grid_list_x(pin_id);
    y = grid_list_y(pin_id);

    [route_line_rows, escape_point_rows] = append_direct_boundary_pin_escape_segment( ...
        route_line_rows, escape_point_rows, ...
        x, y, near_x, far_x, near_y, far_y, pad_pitch);
end

%% 7A. Convert Routed Arcs to Physical Tile Segments
for tile_ix = 1:(n - 1)^2
    row = ceil(tile_ix / (n - 1)); % tile row

    temp1 = (tile_ix - 1) * 6 + total_pins + (1:4);
    [tile_N_n, tile_E_n, tile_S_n, tile_W_n] = deal(temp1(1), temp1(2), temp1(3), temp1(4));

    [pin_NW, pin_NE, pin_SE, pin_SW] = deal( ...
        (tile_N_n - total_pins - 1) / 6 + row, ...
        (tile_N_n - total_pins - 1) / 6 + row + 1, ...
        (tile_N_n - total_pins - 1) / 6 + row + n + 1, ...
        (tile_N_n - total_pins - 1) / 6 + row + n ...
    );

    [tile_arc_N_S, tile_arc_S_N, tile_arc_W_E, tile_arc_E_W] = deal( ...
        tile_N_n - (4 + (n - 2) * 6), ...
        tile_S_n + (4 + (n - 2) * 6), ...
        tile_W_n - 8, ...
        tile_E_n + 8 ...
    );

    tile_adj_arr = [tile_arc_N_S, tile_arc_E_W, tile_arc_S_N, tile_arc_W_E];
    pin_adj_arr = [pin_NW, pin_NE, pin_SE, pin_SW];
    tile_list_arr = [tile_N_n, tile_E_n, tile_S_n, tile_W_n];

    %% 7B. Prevent Invalid Adjacent-Tile Wrapping During Geometry Reconstruction
    tile_row_W_E = ceil((tile_W_n - total_pins) / (6 * (n - 1))) - ...
        ceil((tile_arc_W_E - total_pins) / (6 * (n - 1)));
    tile_row_E_W = ceil((tile_E_n - total_pins) / (6 * (n - 1))) - ...
        ceil((tile_arc_E_W - total_pins) / (6 * (n - 1)));

    if any(~ismember(tile_adj_arr, tile_nodes(1:end - 1))) || any([tile_row_W_E, tile_row_E_W] ~= 0)
        tile_adj_arr(~ismember(tile_adj_arr, tile_nodes(1:end - 1))) = sink;

        if tile_row_W_E ~= 0
            tile_adj_arr(4) = sink;
        elseif tile_row_E_W ~= 0
            tile_adj_arr(2) = sink;
        end
    end

    %% 7C. Count Flow Entering, Leaving, and Starting Inside This Tile
    tile_line = zeros(3, 4); % columns are N, E, S, W

    for i = 1:4
        tile_d = tile_adj_arr(i);
        pin_d = pin_adj_arr(i);
        tile_n = tile_list_arr(i);

        in_ix = find(routed_arc_list(:, 1) == tile_d & routed_arc_list(:, 2) == tile_n);
        out_ix = find(routed_arc_list(:, 1) == tile_n & routed_arc_list(:, 2) == tile_d);
        pin_ix = find(routed_arc_list(:, 1) == pin_d & routed_arc_list(:, 2) == tile_n);

        tile_line(1, i) = sum(routed_arc_list(in_ix, 3));  % into tile_n from tile_d
        tile_line(2, i) = sum(routed_arc_list(out_ix, 3)); % out of tile_n into tile_d
        tile_line(3, i) = sum(routed_arc_list(pin_ix, 3)); % out of pin_n into tile_n

        if all(tile_line(1:2, i) ~= 0)
            warning('Diag_Escape_Router_Function:SimultaneousFlow', ...
                'Simultaneous flow in and out of node %d to/from node %d.', tile_n, tile_d);
        end

        if numel(in_ix) > 1 || numel(out_ix) > 1
            warning('Diag_Escape_Router_Function:DuplicateArcs', ...
                'Duplicate routed arcs detected between node %d and node %d.', tile_n, tile_d);
        end
    end

    %% 7D. Append Internal Tile Segments
    [wire_ends_local, wire_connections, wire_end_types, wire_end_sides] = balanced_arc(tile_line, pad_pitch);
    wire_ends_abs = zeros(0, 2);

    if ~isempty(wire_ends_local)
        wire_ends_abs = wire_ends_local + [grid_list_x(pin_SW), grid_list_y(pin_SW)];

        for i = 1:size(wire_connections, 1)
            point_st = wire_ends_abs(wire_connections(i, 1), :);
            point_end = wire_ends_abs(wire_connections(i, 2), :);

            route_line_rows = append_route_line_row( ...
                route_line_rows, ...
                point_st(1), point_st(2), ...
                point_end(1), point_end(2) ...
            );
        end
    end

    %% 8A. Append Tile-to-Sink Escape Segments
    % Only append escape endpoints for wire-end coordinates that are real
    % outgoing tile-to-sink arcs. The previous implementation appended every
    % wire end that happened to lie on the global boundary, plus direct
    % sunk pins inside every adjacent tile. That over-collected endpoints
    % and created duplicates.
    if ~isempty(wire_ends_abs)
        for side_ix = 1:4
            if tile_adj_arr(side_ix) ~= sink
                continue;
            end

            local_escape_ix = find(wire_end_sides == side_ix & wire_end_types == -1);

            for q = local_escape_ix(:).'
                x = wire_ends_abs(q, 1);
                y = wire_ends_abs(q, 2);

                [route_line_rows, escape_point_rows] = append_tile_boundary_escape_segment( ...
                    route_line_rows, escape_point_rows, ...
                    x, y, side_ix, pad_pitch);
            end
        end
    end
end

%% 9A. Package Route Lines as Table
route_lines = array2table(route_line_rows, ...
    'VariableNames', {'x1', 'y1', 'x2', 'y2'} ...
);
route_lines.Properties.VariableUnits = {'um', 'um', 'um', 'um'};

%% 9B. Package Outer Escape Endpoints as Table
escape_points = array2table(escape_point_rows, ...
    'VariableNames', {'x', 'y'} ...
);
escape_points = unique(escape_points, 'rows', 'stable');
escape_points.Properties.VariableUnits = {'um', 'um'};

end

%% 10A. Balanced Arc Helper
function [coords, pairs, coord_types, coord_sides] = balanced_arc(edges, d)
% BALANCED_ARC Noncrossing matching for square perimeter I/O configuration.
%
% edges is a 3-by-4 matrix:
%   [inputs_N  inputs_E  inputs_S  inputs_W;
%    outputs_N outputs_E outputs_S outputs_W;
%    pins_N    pins_E    pins_S    pins_W]
%
% coords is an N-by-2 matrix of local tile coordinates.
% pairs is an M-by-2 matrix of indices into coords.
% coord_types is +1 for input/pin locations and -1 for output locations.
% coord_sides is 1=N, 2=E, 3=S, 4=W for each coordinate row.

nEdges = 4;
coords = [];
pairs = [];
coord_types = [];
coord_sides = [];

corner_coords = [
    0, d;  % NW
    d, d;  % NE
    d, 0;  % SE
    0, 0   % SW
];

if all(edges == 0)
    return;
end

%% 10B. Generate Ordered Perimeter Points
for side = 1:nEdges
    nIn = edges(1, side);
    nOut = edges(2, side);
    nPin = edges(3, side);
    total = nIn + nOut + nPin;

    if total == 0
        continue;
    end

    total_io = nIn + nOut;

    switch side
        case 1 % North/top edge
            xs = d * linspace(1 / (total_io + 1), 1 - 1 / (total_io + 1), total_io);
            ys = d * ones(1, total_io);

        case 2 % East/right edge
            ys = d * linspace(1 - 1 / (total_io + 1), 1 / (total_io + 1), total_io);
            xs = d * ones(1, total_io);

        case 3 % South/bottom edge
            xs = d * linspace(1 - 1 / (total_io + 1), 1 / (total_io + 1), total_io);
            ys = zeros(1, total_io);

        case 4 % West/left edge
            ys = d * linspace(1 / (total_io + 1), 1 - 1 / (total_io + 1), total_io);
            xs = zeros(1, total_io);
    end

    if nIn > nOut
        io = ones(1, nIn);
    else
        io = -ones(1, nOut);
    end

    if nPin == 1
        xs = [corner_coords(side, 1), xs]; %#ok<AGROW>
        ys = [corner_coords(side, 2), ys]; %#ok<AGROW>
        io = [1, io]; %#ok<AGROW>
    end

    side_vec = side * ones(1, numel(io));

    c = [xs; ys; io; side_vec];
    coords = [coords, c]; %#ok<AGROW>
end

%% 10C. Pair Balanced Perimeter Points
coords = coords.';
types = coords(:, 3);
coord_types = types;
coord_sides = coords(:, 4);
coords = coords(:, 1:2);
n = numel(types);

i = 1;
while i <= n
    if types(i) ~= 1
        i = i + 1;
        continue;
    end

    sumType = 0;
    for j = 0:n - 1
        k = mod(i - 1 + j, n) + 1;
        sumType = sumType + types(k);

        if sumType == 0
            pairs = [pairs; i, k]; %#ok<AGROW>
            break;
        end
    end

    i = i + 1;
end

end

%% 11A. Append Route Line Row Helper
function route_line_rows = append_route_line_row(route_line_rows, x1, y1, x2, y2)
route_line_rows(end + 1, :) = [x1, y1, x2, y2];
end

%% 11B. Append Tile Boundary Escape Segment Helper
function [route_line_rows, escape_point_rows] = append_tile_boundary_escape_segment( ...
    route_line_rows, escape_point_rows, x1, y1, side_ix, pad_pitch)

switch side_ix
    case 1 % North/top edge
        x2 = x1;
        y2 = y1 + pad_pitch;

    case 2 % East/right edge
        x2 = x1 + pad_pitch;
        y2 = y1;

    case 3 % South/bottom edge
        x2 = x1;
        y2 = y1 - pad_pitch;

    case 4 % West/left edge
        x2 = x1 - pad_pitch;
        y2 = y1;

    otherwise
        error('Diag_Escape_Router_Function:InvalidSideIndex', ...
            'side_ix must be 1=N, 2=E, 3=S, or 4=W.');
end

route_line_rows = append_route_line_row(route_line_rows, x1, y1, x2, y2);
escape_point_rows(end + 1, :) = [x2, y2];

end

%% 11C. Append Direct Boundary Pin Escape Segment Helper
function [route_line_rows, escape_point_rows] = append_direct_boundary_pin_escape_segment( ...
    route_line_rows, escape_point_rows, x1, y1, near_x, far_x, near_y, far_y, pad_pitch)

% Preserve the original corner policy: top corners escape vertically upward,
% bottom corners escape vertically downward. Non-corner edge pins escape
% outward normal to their boundary edge.
if x1 == near_x && y1 == near_y
    x2 = x1;
    y2 = y1 + pad_pitch;
elseif x1 == far_x && y1 == near_y
    x2 = x1;
    y2 = y1 + pad_pitch;
elseif x1 == near_x && y1 == far_y
    x2 = x1;
    y2 = y1 - pad_pitch;
elseif x1 == far_x && y1 == far_y
    x2 = x1;
    y2 = y1 - pad_pitch;
elseif x1 == near_x
    x2 = x1 - pad_pitch;
    y2 = y1;
elseif x1 == far_x
    x2 = x1 + pad_pitch;
    y2 = y1;
elseif y1 == near_y
    x2 = x1;
    y2 = y1 + pad_pitch;
elseif y1 == far_y
    x2 = x1;
    y2 = y1 - pad_pitch;
else
    error('Diag_Escape_Router_Function:NonBoundaryDirectSinkPin', ...
        'A direct sink pin was not located on the grid boundary.');
end

route_line_rows = append_route_line_row(route_line_rows, x1, y1, x2, y2);
escape_point_rows(end + 1, :) = [x2, y2];

end
