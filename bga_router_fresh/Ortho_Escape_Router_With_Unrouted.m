function [grid_points,route_lines,escape_points,debug] = ...
    Ortho_Escape_Router_With_Unrouted( ...
    n,pad_diameter,pad_pitch,wire_width,wire_spacing,pad_present,varargin)
% ORTHO_ESCAPE_ROUTER_WITH_UNROUTED Route a partly populated orthogonal BGA.
% The first optional input is vacancy_capacity (default 1). The second is
% an options struct. options.test_force_unrouted_pin_ids is test-only.

narginchk(6,8);
validateattributes(n,{'numeric'},{'scalar','integer','>=',2},mfilename,'n',1);
validateattributes(pad_diameter,{'numeric'}, ...
    {'scalar','positive','finite'},mfilename,'pad_diameter',2);
validateattributes(pad_pitch,{'numeric'}, ...
    {'scalar','positive','finite'},mfilename,'pad_pitch',3);
validateattributes(wire_width,{'numeric'}, ...
    {'scalar','positive','finite'},mfilename,'wire_width',4);
validateattributes(wire_spacing,{'numeric'}, ...
    {'scalar','nonnegative','finite'},mfilename,'wire_spacing',5);
validateattributes(pad_present,{'logical','numeric'}, ...
    {'size',[n n]},mfilename,'pad_present',6);
if ~islogical(pad_present)
    if any(~ismember(pad_present(:),[0 1]))
        error('Ortho_Escape_Router:InvalidPadMap', ...
            'pad_present must contain only logical or 0/1 values.');
    end
    pad_present = logical(pad_present);
end

vacancy_capacity = 1;
if ~isempty(varargin)
    vacancy_capacity = varargin{1};
end
validateattributes(vacancy_capacity,{'numeric'}, ...
    {'scalar','integer','positive','finite'},mfilename,'vacancy_capacity',7);

options = struct('test_force_unrouted_pin_ids',zeros(1,0));
if numel(varargin) >= 2
    supplied_options = varargin{2};
    if ~isstruct(supplied_options) || ~isscalar(supplied_options)
        error('Ortho_Escape_Router:InvalidOptions', ...
            'The eighth input must be a scalar options struct.');
    end
    supplied = fieldnames(supplied_options);
    known = fieldnames(options);
    if any(~ismember(supplied,known))
        bad_ix = find(~ismember(supplied,known),1);
        error('Ortho_Escape_Router:UnknownOption', ...
            'Unknown option: %s.',supplied{bad_ix});
    end
    for option_ix = 1:numel(supplied)
        options.(supplied{option_ix}) = supplied_options.(supplied{option_ix});
    end
end

trace_pitch = wire_width + wire_spacing;
usable_vacancy_width = pad_diameter;
geometric_vacancy_capacity = max(0,floor(usable_vacancy_width/trace_pitch));
if geometric_vacancy_capacity == 0
    error("No trace fits a missing-pad opening: pad_diameter=%g, trace_pitch=%g.", ...
        pad_diameter,trace_pitch)
end
if vacancy_capacity ~= 1 || vacancy_capacity > geometric_vacancy_capacity
    error('Ortho_Escape_Router:UnsupportedVacancyCapacity', ...
        ['The one-layer physical vacancy reconstruction supports exactly ' ...
         'one trace per component.'])
end
% This capacity is an initial approximation only. Final rules must account
% for pad shape, copper clearance, manufacturing tolerances, and layer use.
orth_spacing = pad_pitch;

% The router numbers pads row-by-row, whereas MATLAB linear indexing is
% column-by-column. Transpose before reshaping to preserve the router IDs.
pad_present_by_id = reshape(pad_present.',[],1);
active_pin_count = nnz(pad_present_by_id);
if active_pin_count == 0
    error("At least one pad must be present.")
end

missing_pin_ids = find(~pad_present_by_id).';
missing_rows = ceil(missing_pin_ids/n);
missing_cols = mod(missing_pin_ids-1,n)+1;
boundary_missing = missing_rows == 1 | missing_rows == n | ...
    missing_cols == 1 | missing_cols == n;
if any(boundary_missing)
    bad = find(boundary_missing,1);
    error("Boundary missing pads are not supported: row %d, column %d.", ...
        missing_rows(bad),missing_cols(bad))
end

% Four-neighbor components are computed before graph construction. The
% initial refinement supports rectangular components only; irregular shapes
% are rejected rather than approximated with false internal geometry.
vacancy_components = find_rectangular_missing_components(~pad_present);
num_vacancy_components = numel(vacancy_components);



usable_channel_width = max(0,pad_pitch-pad_diameter);
ocap = floor(usable_channel_width/trace_pitch);
if ocap == 0
    error("No orthogonal trace fits between populated pads.")
end

[grid_coord_x, grid_coord_y] = meshgrid(0:orth_spacing:(n-1)*orth_spacing,0:orth_spacing:(n-1)*orth_spacing); 

grid_list_x = reshape(grid_coord_x.', [], 1);
grid_list_y = flip(reshape(grid_coord_y.', [], 1));


%Classical Ortho Graph 
pin_nodes = 1:n^2; 
tile_nodes = n^2 + (1:(n+1)^2+1); % super sink is the last tile node

top_row    = 1:n+1;
bottom_row = ((n+1)*n+1):(n+1)^2;
left_col   = 1:(n+1):((n+1)*((n+1)-1)+1);
right_col  = (n+1):(n+1):(n+1)^2;
border_points = [top_row, right_col(2:end-1), fliplr(bottom_row), fliplr(left_col(2:end-1)), length(tile_nodes)];


sink_nodes = tile_nodes(border_points); 
tile_nodes(border_points) = [];
clear top_row bottom_row left_col right_col border_points

% col1: Node #, col2: Arc endpoints, col3: capacity, col4: cost, col5: supply
sink = sink_nodes(end); %super sink 

num_missing_pads = numel(missing_pin_ids);
nodes_list = cell(sink,5);

total_pins = length(pin_nodes); 

for sink_init_ix = 1:(numel(sink_nodes)-1)
    i = sink_nodes(sink_init_ix);
    nodes_list{i,5} = 0; 
end
nodes_list{sink,5} = -active_pin_count;
nodes_list{sink,1} = sink;

for pin_ix = 1:numel(pin_nodes)
    pin_n = pin_nodes(pin_ix);
    % Missing geometric pin nodes remain in the ID space with zero supply,
    % but carry no arcs. Separate vacancy_in/out nodes model routing space.
    if ~pad_present_by_id(pin_n)
        nodes_list(pin_n,1:5) = {pin_n,[],[],[],0};
        continue
    end

    row = ceil(pin_n/(n)); 
    pin_arc_NW = pin_n+n^2+(row-1);
    pin_arc_SW = pin_arc_NW+(n+1); 
    pin_arc_NE = pin_arc_NW+1; 
    pin_arc_SE = pin_arc_SW+1;
    pin_adj_arr = [ pin_arc_NW, pin_arc_NE, pin_arc_SE,  pin_arc_SW];

    nodes_list(pin_n,1:5) = [{pin_n}... %Pin  
    {pin_adj_arr}...                    %Arc Heads
    {ones(1,length(pin_adj_arr))}...    %Capacity
    {ones(1,length(pin_adj_arr))}...    %Cost
    {1}];                               %Supply
end
clear pin_arc_NW pin_arc_NE pin_arc_SE  pin_arc_SW pin_adj_arr row pin_n
for tile_ix = 1:numel(tile_nodes)
    tile_n = tile_nodes(tile_ix);
    tile_arc_N = tile_n - (n+1); 
    tile_arc_S = tile_n + (n+1); 
    tile_arc_W = tile_n - 1; 
    tile_arc_E = tile_n + 1;
    tile_adj_arr = [ tile_arc_N, tile_arc_E, tile_arc_S, tile_arc_W ];

    nodes_list(tile_n,1:5) = [{tile_n}...   %Pin  
    {tile_adj_arr}...                       %Arc Heads
    {ocap.*ones(1,length(tile_adj_arr))}... %Capacity
    {ones(1,length(tile_adj_arr))}...       %Cost
    {0}];                                   %Supply         
end
clear tile_arc_N tile_arc_E tile_arc_S tile_arc_W tile_adj_arr tile_n

for sink_ix = 1:(numel(sink_nodes)-1)
    sink_n = sink_nodes(sink_ix);
    nodes_list(sink_n,1:5) = [{sink_n}...   %Pin
        {sink}...                           %Arc Heads     
        {active_pin_count}...             %Capacity
        {0}...                              %Cost
        {0}];                               %Supply 
end
clear sink_n

% Store the complete original graph before adding any vacancy structure.
baseline_nodes_list = nodes_list;
baseline_sink = sink;
baseline_active_pin_count = active_pin_count;
baseline_num_nodes = size(baseline_nodes_list,1);
baseline_num_arcs = sum(cellfun(@numel,baseline_nodes_list(:,2)));

% Orthogonal rectangular-component vacancy graph
% ------------------------------------------------
% Each missing cell has separate pre-gate and post-gate center nodes. Cells
% sharing a missing side are joined directly in both orthogonal directions,
% so no artificial boundary remains between adjacent vacancies.
%
% Only exterior sides receive explicit N/E/S/W port pairs:
%   exterior lattice corners -> side_port_in -> pre cell grid
%   post cell grid -> side_port_out -> exterior lattice corners
% The component's pre grid reaches one physical anchor, crosses the single
% vacancy_in -> vacancy_out bottleneck, then leaves through the post grid.
% No diagonal internal arcs exist. NW-to-SE and NE-to-SW therefore require
% explicit horizontal/vertical port and center segments, never a direct edge.
next_node_id = sink+1;
vacancy_node_xy = nan(sink,2);
for component_ix = 1:num_vacancy_components
    cells = vacancy_components(component_ix).cells;
    cell_count = size(cells,1);
    pre_ids = next_node_id:next_node_id+cell_count-1;
    next_node_id = next_node_id+cell_count;
    post_ids = next_node_id:next_node_id+cell_count-1;
    next_node_id = next_node_id+cell_count;
    port_in_ids = zeros(cell_count,4);  % N,E,S,W; zero means internal side
    port_out_ids = zeros(cell_count,4);
    exterior_nodes = cell(cell_count,4);

    for cell_ix = 1:cell_count
        row = cells(cell_ix,1); col = cells(cell_ix,2);
        missing_pin_n = (row-1)*n+col;
        pin_arc_NW = missing_pin_n+n^2+(row-1);
        pin_arc_SW = pin_arc_NW+(n+1);
        pin_arc_NE = pin_arc_NW+1;
        pin_arc_SE = pin_arc_SW+1;
        side_corners = {[pin_arc_NW pin_arc_NE], ... % North side
            [pin_arc_NE pin_arc_SE], ...             % East side
            [pin_arc_SW pin_arc_SE], ...             % South side
            [pin_arc_NW pin_arc_SW]};                % West side
        neighbor_rc = [row-1 col; row col+1; row+1 col; row col-1];
        for side_ix = 1:4
            neighbor_missing = any(all(cells == neighbor_rc(side_ix,:),2));
            if ~neighbor_missing
                port_in_ids(cell_ix,side_ix) = next_node_id;
                port_out_ids(cell_ix,side_ix) = next_node_id+1;
                next_node_id = next_node_id+2;
                exterior_nodes{cell_ix,side_ix} = side_corners{side_ix};
            end
        end
    end
    vacancy_in = next_node_id;
    vacancy_out = next_node_id+1;
    next_node_id = next_node_id+2;

    vacancy_components(component_ix).pin_ids = ...
        (cells(:,1)-1)*n+cells(:,2);
    vacancy_components(component_ix).pre_ids = pre_ids;
    vacancy_components(component_ix).post_ids = post_ids;
    vacancy_components(component_ix).port_in_ids = port_in_ids;
    vacancy_components(component_ix).port_out_ids = port_out_ids;
    vacancy_components(component_ix).vacancy_in = vacancy_in;
    vacancy_components(component_ix).vacancy_out = vacancy_out;
    vacancy_components(component_ix).exterior_nodes = exterior_nodes;
end
nodes_list(end+1:next_node_id-1,1:5) = cell(next_node_id-1-sink,5);
vacancy_node_xy(end+1:next_node_id-1,1:2) = nan(next_node_id-1-sink,2);

for component_ix = 1:num_vacancy_components
    component = vacancy_components(component_ix);
    cells = component.cells;
    for cell_ix = 1:size(cells,1)
        row = cells(cell_ix,1); col = cells(cell_ix,2);
        center_xy = [(col-1)*pad_pitch,(n-row)*pad_pitch];
        pre_id = component.pre_ids(cell_ix);
        post_id = component.post_ids(cell_ix);
        nodes_list(pre_id,1:5) = {pre_id,[],[],[],0};
        nodes_list(post_id,1:5) = {post_id,[],[],[],0};
        vacancy_node_xy([pre_id post_id],:) = repmat(center_xy,2,1);

        % Orthogonal center-grid connections across shared missing sides.
        shared_side_deltas = [0 1;1 0];
        for delta_ix = 1:size(shared_side_deltas,1)
            delta = shared_side_deltas(delta_ix,:);
            neighbor = [row col]+delta;
            neighbor_ix = find(all(cells == neighbor,2),1);
            if ~isempty(neighbor_ix)
                nodes_list = add_directed_arc(nodes_list,pre_id, ...
                    component.pre_ids(neighbor_ix),vacancy_capacity,1);
                nodes_list = add_directed_arc(nodes_list, ...
                    component.pre_ids(neighbor_ix),pre_id,vacancy_capacity,1);
                nodes_list = add_directed_arc(nodes_list,post_id, ...
                    component.post_ids(neighbor_ix),vacancy_capacity,1);
                nodes_list = add_directed_arc(nodes_list, ...
                    component.post_ids(neighbor_ix),post_id,vacancy_capacity,1);
            end
        end

        side_offsets = [0 pad_diameter/2;pad_diameter/2 0; ...
            0 -pad_diameter/2;-pad_diameter/2 0];
        for side_ix = 1:4
            port_in = component.port_in_ids(cell_ix,side_ix);
            if port_in == 0
                continue
            end
            port_out = component.port_out_ids(cell_ix,side_ix);
            nodes_list(port_in,1:5) = {port_in,pre_id, ...
                vacancy_capacity,0,0};
            nodes_list(port_out,1:5) = {port_out,[],[],[],0};
            nodes_list = add_directed_arc(nodes_list,post_id,port_out, ...
                vacancy_capacity,0);
            vacancy_node_xy([port_in port_out],:) = ...
                repmat(center_xy+side_offsets(side_ix,:),2,1);
            corners = component.exterior_nodes{cell_ix,side_ix};
            for corner_ix = 1:numel(corners)
                corner = corners(corner_ix);
                nodes_list = add_directed_arc(nodes_list,corner,port_in, ...
                    vacancy_capacity,0);
                nodes_list = add_directed_arc(nodes_list,port_out,corner, ...
                    vacancy_capacity,0);
            end
        end
    end

    % A deterministic anchor in the component's pre/post orthogonal grids.
    anchor_ix = ceil(size(cells,1)/2);
    vin = component.vacancy_in; vout = component.vacancy_out;
    nodes_list(vin,1:5) = {vin,vout,vacancy_capacity,1,0};
    nodes_list(vout,1:5) = {vout,component.post_ids(anchor_ix), ...
        vacancy_capacity,0,0};
    nodes_list = add_directed_arc(nodes_list,component.pre_ids(anchor_ix), ...
        vin,vacancy_capacity,0);
    anchor_xy = vacancy_node_xy(component.pre_ids(anchor_ix),:);
    vacancy_node_xy([vin vout],:) = repmat(anchor_xy,2,1);
end

% Snapshot the complete orthogonal physical graph before bookkeeping.
physical_num_nodes = size(nodes_list,1);
physical_num_arcs = sum(cellfun(@numel,nodes_list(:,2)));
active_pin_ids = pin_nodes(pad_present_by_id);

% Test-only deterministic congestion: disable only normal physical source
% capacities for explicitly listed active pins.
forced_unrouted_ids = reshape(options.test_force_unrouted_pin_ids,1,[]);
if any(forced_unrouted_ids ~= fix(forced_unrouted_ids)) || ...
        any(~ismember(forced_unrouted_ids,active_pin_ids))
    error('Ortho_Escape_Router:InvalidTestOverride', ...
        'test_force_unrouted_pin_ids must contain active row-major pad IDs.');
end
for forced_ix = 1:numel(forced_unrouted_ids)
    forced_pin_id = forced_unrouted_ids(forced_ix);
    nodes_list{forced_pin_id,3}(:) = 0;
end

max_physical_arc_cost = 0;
for physical_ix = 1:physical_num_nodes
    if ~isempty(nodes_list{physical_ix,4})
        max_physical_arc_cost = max(max_physical_arc_cost, ...
            max(nodes_list{physical_ix,4}));
    end
end
max_single_route_cost = physical_num_nodes*max(1,max_physical_arc_cost);
unrouted_penalty = active_pin_count*max_single_route_cost+1;
% This dominates the conservative total physical cost bound, so MCMF first
% maximizes physical routes and then minimizes their cost for equal rejects.

unrouted_node = physical_num_nodes+1;
nodes_list(unrouted_node,1:5) = {unrouted_node,sink, ...
    active_pin_count,0,0};
for active_ix = 1:numel(active_pin_ids)
    active_pin_id = active_pin_ids(active_ix);
    nodes_list = add_directed_arc(nodes_list,active_pin_id, ...
        unrouted_node,1,unrouted_penalty);
end

num_nodes = size(nodes_list,1);
num_arcs = sum(cellfun(@numel,nodes_list(:,2)));

if num_vacancy_components == 0
    assert(physical_num_nodes == baseline_num_nodes && ...
        physical_num_arcs == baseline_num_arcs && sink == baseline_sink && ...
        active_pin_count == baseline_active_pin_count, ...
        'Ortho_Escape_Router:BaselineGraphChanged', ...
        'The no-vacancy physical graph differs from the original graph.');
end

%% Graph validation before entering native code
all_tails = zeros(num_arcs,1);
all_heads = zeros(num_arcs,1);
arc_cursor = 1;
node_supplies = zeros(num_nodes,1);
for node_ix = 1:num_nodes
    assert(isequal(nodes_list{node_ix,1},node_ix), ...
        "Node %d is not represented correctly in nodes_list.",node_ix)
    heads = nodes_list{node_ix,2};
    capacities = nodes_list{node_ix,3};
    costs = nodes_list{node_ix,4};
    supply = nodes_list{node_ix,5};
    if isempty(heads)
        assert(isempty(capacities) && isempty(costs), ...
            "Node %d has arcs without matching capacities/costs.",node_ix)
    else
        assert(numel(heads) == numel(capacities) && ...
            numel(heads) == numel(costs), ...
            "Node %d has mismatched head/capacity/cost lengths.",node_ix)
        assert(all(heads == fix(heads) & heads >= 1 & heads <= num_nodes), ...
            "Node %d has a noninteger or out-of-range arc head.",node_ix)
        assert(all(isfinite(capacities) & capacities >= 0 & ...
            capacities == fix(capacities)), ...
            "Node %d has an invalid capacity.",node_ix)
        assert(all(isfinite(costs) & costs >= 0), ...
            "Node %d has an invalid cost.",node_ix)
        arc_range = arc_cursor:arc_cursor+numel(heads)-1;
        all_tails(arc_range) = node_ix;
        all_heads(arc_range) = heads(:);
        arc_cursor = arc_cursor + numel(heads);
    end
    if ~isempty(supply)
        node_supplies(node_ix) = supply;
    end
end
assert(arc_cursor-1 == num_arcs, ...
    "num_arcs does not equal the outgoing-arc total.")
assert(all((1:num_nodes).' == fix((1:num_nodes).')), ...
    "Node IDs must be positive integers.")
assert(sum(node_supplies > 0) == active_pin_count && ...
    sum(node_supplies(node_supplies > 0)) == active_pin_count, ...
    "Populated-pad supply does not equal active_pin_count.")
assert(node_supplies(sink) == -active_pin_count && ...
    sum(node_supplies) == 0, ...
    "Total source supply does not equal total sink demand.")
assert(all(node_supplies(pin_nodes(pad_present_by_id)) == 1), ...
    "A populated pad does not have supply 1.")
assert(all(node_supplies(pin_nodes(~pad_present_by_id)) == 0), ...
    "A missing pad does not have supply 0.")
for component_ix = 1:num_vacancy_components
    component = vacancy_components(component_ix);
    component_nodes = component_node_ids(component);
    assert(all(cellfun(@(x) ~isempty(x),nodes_list(component_nodes,1))), ...
        "Vacancy component %d has an unrepresented node.",component_ix)
    assert(nnz(component.port_in_ids) > 0 && nnz(component.port_out_ids) > 0, ...
        "Vacancy component %d has no usable entrance or exit.",component_ix)
end
directed_edges = [all_tails all_heads];
assert(size(unique(directed_edges,"rows"),1) == num_arcs, ...
    "Duplicate directed arcs were detected.")




%% Run Graph
% Reuse an existing compatible binary; never compile during a router call.
if exist("mcmf_mex","file") ~= 3
    error('Ortho_Escape_Router:MissingMexSolver', ...
        'A compatible compiled mcmf_mex binary must be on the MATLAB path.')
end
routed_arc_list = mcmf_mex(nodes_list,num_nodes,num_arcs);

%% Missing-pad transit diagnostics
positive_flow_arc_list = ...
    routed_arc_list(routed_arc_list(:,3) ~= 0,:);
total_sink_flow = sum(positive_flow_arc_list( ...
    positive_flow_arc_list(:,2) == sink,3));
source_flow = zeros(active_pin_count,1);
fallback_flow_by_pin = zeros(active_pin_count,1);
for active_ix = 1:active_pin_count
    pin_id = active_pin_ids(active_ix);
    source_flow(active_ix) = sum(routed_arc_list( ...
        routed_arc_list(:,1) == pin_id,3));
    fallback_flow_by_pin(active_ix) = sum(routed_arc_list( ...
        routed_arc_list(:,1) == pin_id & ...
        routed_arc_list(:,2) == unrouted_node,3));
end
if any(source_flow ~= 1)
    error('Ortho_Escape_Router:InvalidPadFlow', ...
        'Every active pad must send exactly one total unit.');
end
if any(fallback_flow_by_pin ~= 0 & fallback_flow_by_pin ~= 1)
    error('Ortho_Escape_Router:InvalidFallbackFlow', ...
        'Every pad fallback arc must carry zero or one unit.');
end
physical_source_flow = source_flow-fallback_flow_by_pin;
if any(physical_source_flow ~= 0 & physical_source_flow ~= 1) || ...
        any(physical_source_flow+fallback_flow_by_pin ~= 1)
    error('Ortho_Escape_Router:InvalidRoutingChoice', ...
        'Each active pad must use physical routing or fallback, not both.');
end
unrouted_mask = fallback_flow_by_pin > 0;
unrouted_pin_ids = active_pin_ids(unrouted_mask);
routed_pin_ids = active_pin_ids(~unrouted_mask);
num_unrouted = numel(unrouted_pin_ids);
num_routed = numel(routed_pin_ids);
routing_complete = num_unrouted == 0;
unrouted_flow = sum(fallback_flow_by_pin);
unrouted_to_sink_flow = sum(routed_arc_list( ...
    routed_arc_list(:,1) == unrouted_node & ...
    routed_arc_list(:,2) == sink,3));
unrouted_arc_list = positive_flow_arc_list( ...
    positive_flow_arc_list(:,1) == unrouted_node | ...
    positive_flow_arc_list(:,2) == unrouted_node,:);
if total_sink_flow ~= active_pin_count
    error('Ortho_Escape_Router:SinkFlowMismatch', ...
        'Sink received %g units; expected %d.',total_sink_flow,active_pin_count);
end
if num_routed+num_unrouted ~= active_pin_count
    error('Ortho_Escape_Router:PinCountMismatch', ...
        'Routed and unrouted counts do not equal active pins.');
end
if unrouted_flow ~= num_unrouted
    error('Ortho_Escape_Router:UnroutedFlowMismatch', ...
        'Fallback flow does not equal the number of unrouted pins.');
end
if unrouted_to_sink_flow ~= num_unrouted
    error('Ortho_Escape_Router:UnroutedSinkFlowMismatch', ...
        'Unrouted-node sink flow does not equal rejected-pad flow.');
end
if ~routing_complete
    warning('Ortho_Escape_Router:UnroutedPins', ...
        '%d of %d active pads physically routed; unrouted pad IDs: %s', ...
        num_routed,active_pin_count,strtrim(sprintf('%d ',unrouted_pin_ids)));
end
physical_flow_arc_list = positive_flow_arc_list( ...
    positive_flow_arc_list(:,1) ~= unrouted_node & ...
    positive_flow_arc_list(:,2) ~= unrouted_node,:);

used_vacancy_component = false(1,num_vacancy_components);
component_bottleneck_flow = zeros(1,num_vacancy_components);
for component_ix = 1:num_vacancy_components
    component = vacancy_components(component_ix);
    component_nodes = component_node_ids(component);
    associated = ismember(physical_flow_arc_list(:,1),component_nodes) | ...
        ismember(physical_flow_arc_list(:,2),component_nodes);
    component_arcs = physical_flow_arc_list(associated,:);
    bottleneck = routed_arc_list(:,1) == component.vacancy_in & ...
        routed_arc_list(:,2) == component.vacancy_out;
    component_bottleneck_flow(component_ix) = sum(routed_arc_list(bottleneck,3));
    used_vacancy_component(component_ix) = ...
        component_bottleneck_flow(component_ix) > 0;
    assert(component_bottleneck_flow(component_ix) <= vacancy_capacity, ...
        "Vacancy component %d exceeded its bottleneck capacity.",component_ix)
end

%% Generate Route

conv_arr = orth_spacing.*[0,-1;-1,-1;-1,0;0,0];
route_line_rows = zeros(0,4);
escape_point_rows = zeros(0,2);

% Reconstruct actual positive-flow vacancy arcs with their existing
% orthogonal node coordinates. Bookkeeping arcs were filtered earlier.
plot_node_xy = vacancy_node_xy;
for lattice_local = 1:(n+1)^2
    lattice_id = n^2+lattice_local;
    lattice_row = ceil(lattice_local/(n+1));
    lattice_col = mod(lattice_local-1,n+1)+1;
    plot_node_xy(lattice_id,:) = [(lattice_col-1)*pad_pitch, ...
        (n+1-lattice_row)*pad_pitch];
end
for component_ix = 1:num_vacancy_components
    component = vacancy_components(component_ix);
    component_nodes = component_node_ids(component);
    associated = ismember(physical_flow_arc_list(:,1),component_nodes) | ...
        ismember(physical_flow_arc_list(:,2),component_nodes);
    component_arcs = physical_flow_arc_list(associated,:);
    for arc_ix = 1:size(component_arcs,1)
        tail_xy = plot_node_xy(component_arcs(arc_ix,1),:);
        head_xy = plot_node_xy(component_arcs(arc_ix,2),:);
        if all(isfinite([tail_xy head_xy])) && any(tail_xy ~= head_xy)
            route_line_rows(end+1,:) = [tail_xy head_xy]; %#ok<AGROW>
        end
    end
end

render_tile_nodes = [tile_nodes sink_nodes(1:end-1)];
for render_ix = 1:numel(render_tile_nodes)
    tile_n = render_tile_nodes(render_ix);

    % Preamble to route edge cases of the sink nodes 
    if ismember(tile_n,sink_nodes)
        row = ceil((tile_n-total_pins)/(n+1)); %this is TILE row, tile_row = pin_row + 1 
        col = mod((tile_n-total_pins)-1,(n+1))+1;
        if all([row,col] == [1,1])  
            [pin_NW, pin_NE, pin_SE, pin_SW] = deal(NaN,NaN,tile_n - n^2-row+1,nan); 
            [tile_N, tile_E, tile_S, tile_W] = deal(sink, tile_n + 1,tile_n + (n+1),nan);
        elseif all([row,col] == [n+1,1])  
            [pin_NW, pin_NE, pin_SE, pin_SW] = deal(nan,tile_n - n^2-row-n+1,nan,nan); 
            [tile_N, tile_E, tile_S, tile_W] = deal(tile_n - (n+1), tile_n + 1 ,sink,nan);
        elseif all([row,col] == [1,n+1])  
            [pin_NW, pin_NE, pin_SE, pin_SW] = deal(NaN,nan,nan,tile_n - n^2-row); 
            [tile_N, tile_E, tile_S, tile_W] = deal(sink, nan ,tile_n + (n+1),tile_n - 1);
        elseif all([row,col] == [n+1,n+1])
            [pin_NW, pin_NE, pin_SE, pin_SW] = deal(tile_n - n^2-row-n,nan,nan,nan); 
            [tile_N, tile_E, tile_S, tile_W] = deal(tile_n - (n+1), nan,sink,tile_n - 1);
        elseif row == 1
            [pin_NW, pin_NE, pin_SE, pin_SW] = deal(nan,nan,tile_n - n^2-row+1,tile_n - n^2-row); 
            [tile_N, tile_E, tile_S, tile_W] = deal(sink, tile_n + 1,tile_n + (n+1),tile_n - 1);
        elseif row == n+1
            [pin_NW, pin_NE, pin_SE, pin_SW] = deal(tile_n - n^2-row-n,tile_n - n^2-row-n+1,nan,nan); 
            [tile_N, tile_E, tile_S, tile_W] = deal(tile_n - (n+1), tile_n + 1,sink,tile_n - 1); 
        elseif col == n+1
            [pin_NW, pin_NE, pin_SE, pin_SW] = deal(tile_n - n^2-row-n,nan,nan,tile_n - n^2-row); 
            [tile_N, tile_E, tile_S, tile_W] = deal(tile_n - (n+1), sink,tile_n + (n+1),tile_n - 1);
        elseif col == 1
            [pin_NW, pin_NE, pin_SE, pin_SW] = deal(nan,tile_n - n^2-row-n+1,tile_n - n^2-row+1,nan); 
            [tile_N, tile_E, tile_S, tile_W] = deal(tile_n - (n+1), tile_n + 1,tile_n + (n+1),sink);
        else
            error("Alg Error - Non border sink node")
        end
    else
        row = ceil((tile_n-total_pins)/(n+1)); %this is TILE row, tile_row = pin_row + 1 
        % pin_NW = tile_n - n^2-row-n;
        % pin_NE = pin_NW+1;
        % pin_SE = pin_NE+n;
        % pin_SW = pin_SE-1;
        % tile_N = tile_n - (n+1) ;
        % tile_E = tile_n + 1;
        % tile_S = tile_n + (n+1) ;
        % tile_W = tile_n - 1;
        [pin_NW, pin_NE, pin_SE, pin_SW] = deal(tile_n - n^2-row-n,tile_n - n^2-row-n+1,tile_n - n^2-row+1,tile_n - n^2-row); 
        [tile_N, tile_E, tile_S, tile_W] = deal(tile_n - (n+1), tile_n + 1 ,tile_n + (n+1),tile_n - 1); 
    end
    tile_adj_arr = [tile_N tile_E tile_S tile_W]; %N E S W
    pin_adj_arr = [pin_NW pin_NE pin_SE pin_SW];


    tile_line = zeros(3,4); %N E S W
    %


    % Find how many nodes are entering/leaving any direction
    for i = 1:4 %N E S W
        tile_d = tile_adj_arr(i); 
        pin_d = pin_adj_arr(i); 
        in_ix = find(physical_flow_arc_list(:,1) == tile_d & ...
            physical_flow_arc_list(:,2) == tile_n);
        out_ix = find(physical_flow_arc_list(:,1) == tile_n & ...
            physical_flow_arc_list(:,2) == tile_d);
        pin_ix = find(physical_flow_arc_list(:,1) == pin_d & ...
            physical_flow_arc_list(:,2) == tile_n);
        tile_line(1,i) = sum(physical_flow_arc_list(in_ix,3));
        tile_line(2,i) = sum(physical_flow_arc_list(out_ix,3));
        tile_line(3,i) = sum(physical_flow_arc_list(pin_ix,3));

        if all(tile_line(1:2,i) ~= 0)
            warning('Ortho_Escape_Router:SimultaneousFlow', ...
                'Simultaneous flow enters and leaves lattice node %d.',tile_n)
        end
        if numel(in_ix) > 1 || numel(out_ix) > 1
            warning('Ortho_Escape_Router:DuplicateRoutedArcs', ...
                'Duplicate routed arcs detected between nodes %d and %d.', ...
                tile_n,tile_d)
        end

    end
    
    [wire_ends,wire_connections,wire_types,wire_sides] = ...
        balanced_arc(tile_line,orth_spacing);
    % wire_connections
    if isempty(wire_ends)
        continue; 
    end
    % % (0,0) of a tile is at pin SW 
    %conversion array for SW pin

    if ismember(tile_n,tile_nodes)
        wire_ends = wire_ends + [grid_list_x(pin_SW),grid_list_y(pin_SW)]; 
    else
        idx = find(~isnan(pin_adj_arr), 1, 'first');
        x_shift = grid_list_x(pin_adj_arr(idx))+conv_arr(idx,1); 
        y_shift = grid_list_y(pin_adj_arr(idx))+conv_arr(idx,2); 
        wire_ends = wire_ends + [x_shift,y_shift];
    end
    
    for i = 1:size(wire_connections,1)
        point_st = wire_ends(wire_connections(i,1),:);
        point_end = wire_ends(wire_connections(i,2),:); 
        route_line_rows(end+1,:) = [point_st point_end]; %#ok<AGROW>
    end
    for side_ix = 1:4
        if ~isequal(tile_adj_arr(side_ix),sink)
            continue
        end
        output_ix = find(wire_sides == side_ix & wire_types == -1);
        for escape_ix = 1:numel(output_ix)
            q = output_ix(escape_ix);
            escape_point_rows(end+1,:) = wire_ends(q,:); %#ok<AGROW>
        end
    end
end

grid_points = table(grid_list_x(pad_present_by_id), ...
    grid_list_y(pad_present_by_id),'VariableNames',{'x','y'});
grid_points.Properties.VariableUnits = {'um','um'};
route_line_rows = remove_duplicate_lines(route_line_rows);
route_lines = array2table(route_line_rows, ...
    'VariableNames',{'x1','y1','x2','y2'});
route_lines.Properties.VariableUnits = {'um','um','um','um'};
escape_point_rows = unique(escape_point_rows,'rows','stable');
escape_points = array2table(escape_point_rows, ...
    'VariableNames',{'x','y'});
escape_points.Properties.VariableUnits = {'um','um'};

debug = struct('pad_present',pad_present, ...
    'missing_pin_ids',missing_pin_ids,'active_pin_count',active_pin_count, ...
    'active_pin_ids',active_pin_ids,'routing_complete',routing_complete, ...
    'routed_pin_ids',routed_pin_ids,'unrouted_pin_ids',unrouted_pin_ids, ...
    'num_routed',num_routed,'num_unrouted',num_unrouted, ...
    'total_sink_flow',total_sink_flow,'unrouted_flow',unrouted_flow, ...
    'unrouted_to_sink_flow',unrouted_to_sink_flow, ...
    'unrouted_node',unrouted_node,'unrouted_penalty',unrouted_penalty, ...
    'unrouted_arc_list',unrouted_arc_list, ...
    'positive_flow_arc_list',positive_flow_arc_list, ...
    'physical_flow_arc_list',physical_flow_arc_list, ...
    'physical_num_nodes',physical_num_nodes, ...
    'physical_num_arcs',physical_num_arcs,'num_nodes',num_nodes, ...
    'num_arcs',num_arcs,'vacancy_components',vacancy_components, ...
    'component_bottleneck_flow',component_bottleneck_flow, ...
    'used_vacancy_component',used_vacancy_component, ...
    'vacancy_capacity',vacancy_capacity,'source_flow',source_flow, ...
    'fallback_flow_by_pin',fallback_flow_by_pin, ...
    'physical_source_flow',physical_source_flow, ...
    'node_supplies',node_supplies, ...
    'test_force_unrouted_pin_ids',forced_unrouted_ids, ...
    'vacancy_node_xy',vacancy_node_xy);
end

function [coords,pairs,coord_types,coord_sides] = balanced_arc(edges,d)
% BALANCED_ARC  Noncrossing matching for square perimeter I/O configuration
%   edges is a 2x4 matrix: 
%   [inputs_N inputs_E inputs_S inputs_W;
%    outputs_N outputs_E outputs_S outputs_W]
%
%   coords: N×3 matrix [x y type] with type=1(input) or -1(output)
%   pairs: M×2 matrix of indices into coords (start,end) giving matched pairs
    nEdges = 4;
    
    % Preallocate storage
    coords = [];
    pairs = [];
    coord_types = zeros(0,1);
    coord_sides = zeros(0,1);

    corner_coords = [
        0, d;  % NW
        d, d;  % NE
        d, 0;  % SE
        0, 0   % SW
    ];
    if all(edges == 0,'all')
        return
    end
    % define sides in clockwise order: N, E, S, W
    % we'll start just to the right of top-left corner and move clockwise
    for side = 1:nEdges
        nIn  = edges(1, side);
        nOut = edges(2, side);
        nPin = edges(3,side); 
        total = nIn + nOut + nPin;
        if total == 0
            continue;
        end
        total_io = nIn + nOut; 
        switch side
            case 1 % North (top edge)
                xs = d*linspace(1/(total_io+1), 1-1/(total_io+1), total_io);
                ys = d*ones(1,total_io);
                
            case 2 % East (right edge)
                ys = d*linspace(1 - 1/(total_io+1), 1/(total_io+1), total_io);
                xs = d*ones(1,total_io);
            case 3 % South (bottom edge)
                xs = d*linspace(1 - 1/(total_io+1), 1/(total_io+1), total_io);
                ys = 0*ones(1,total_io);
            case 4 % West (left edge)
                ys = d*linspace(1/(total_io+1), 1 - 1/(total_io+1), total_io);
                xs = 0*ones(1,total_io);
        end
        
        if nIn > nOut
            io = ones(1,nIn); 
        else
            io = -ones(1,nOut); 
        end
        if nPin == 1 
            xs = [corner_coords(side,1),xs];
            ys = [corner_coords(side,2),ys];
            io = [ 1, io]; 
        end

        % fill in inputs first, then outputs
        c  = [xs;   ys;  io ];
        coords = [coords, c];
        coord_sides = [coord_sides;side*ones(numel(io),1)]; %#ok<AGROW>
    end

    coords = coords.';  % make N×3
    types = coords(:,3);
    coord_types = types;
    coords = coords(:,1:2);
    n = numel(types);

    %--- Balanced arc pairing ---
    i = 1;
    while i <= n
        if types(i) ~= 1
            i = i + 1;
            continue;
        end
        sumType = 0;
        for j = 0:n-1
            k = mod(i-1+j, n) + 1;
            sumType = sumType + types(k);
            if sumType == 0
                pairs = [pairs; i, k];
                break;
            end
        end
        i = i + 1;
    end
end

function lines = remove_duplicate_lines(lines)
if isempty(lines)
    return
end
swap = lines(:,1) > lines(:,3) | ...
    (lines(:,1) == lines(:,3) & lines(:,2) > lines(:,4));
canonical = lines;
canonical(swap,:) = lines(swap,[3 4 1 2]);
[~,keep] = unique(canonical,'rows','stable');
lines = lines(sort(keep),:);
end

function components = find_rectangular_missing_components(missing_mask)
% Four-neighbor flood fill followed by strict rectangle validation.
    [nr,nc] = size(missing_mask);
    visited = false(nr,nc);
    components = struct('cells',{});
    for start_r = 1:nr
        for start_c = 1:nc
            if ~missing_mask(start_r,start_c) || visited(start_r,start_c)
                continue
            end
            queue = [start_r start_c];
            visited(start_r,start_c) = true;
            cells = zeros(0,2);
            while ~isempty(queue)
                current = queue(1,:);
                queue(1,:) = [];
                cells(end+1,:) = current; %#ok<AGROW>
                neighbors = current+[ -1 0;1 0;0 -1;0 1];
                for neighbor_ix = 1:4
                    rr = neighbors(neighbor_ix,1);
                    cc = neighbors(neighbor_ix,2);
                    if rr >= 1 && rr <= nr && cc >= 1 && cc <= nc && ...
                            missing_mask(rr,cc) && ~visited(rr,cc)
                        visited(rr,cc) = true;
                        queue(end+1,:) = [rr cc]; %#ok<AGROW>
                    end
                end
            end
            cells = sortrows(cells,[1 2]);
            rspan = min(cells(:,1)):max(cells(:,1));
            cspan = min(cells(:,2)):max(cells(:,2));
            components(end+1).cells = cells; %#ok<AGROW>
            if size(cells,1) ~= numel(rspan)*numel(cspan) || ~all(missing_mask(rspan,cspan),'all')
                error('Ortho_Escape_Router:IrregularVacancy','Unsupported irregular missing-pad component beginning at row %d, column %d. Only rectangles are supported.',start_r,start_c);
            end
        end
    end
end

function nodes_list = add_directed_arc(nodes_list,tail,head,capacity,cost)
% Append one exact directed arc while keeping parallel metadata aligned.
    if ~isscalar(tail) || ~isscalar(head) || ...
            ~isscalar(capacity) || ~isscalar(cost)
        error('Ortho_Escape_Router:NonScalarArcField', ...
            ['tail, head, capacity, and cost must all be scalar. Sizes: ' ...
             'tail=%s head=%s capacity=%s cost=%s.'], ...
            mat2str(size(tail)),mat2str(size(head)), ...
            mat2str(size(capacity)),mat2str(size(cost)));
    end
    nodes_list{tail,2} = [nodes_list{tail,2},head];
    nodes_list{tail,3} = [nodes_list{tail,3},capacity];
    nodes_list{tail,4} = [nodes_list{tail,4},cost];
end

function ids = component_node_ids(component)
% Normalize every component ID collection to one row before concatenation.
    ids = [reshape(component.pre_ids,1,[]), ...
        reshape(component.post_ids,1,[]), ...
        reshape(component.port_in_ids(component.port_in_ids>0),1,[]), ...
        reshape(component.port_out_ids(component.port_out_ids>0),1,[]), ...
        component.vacancy_in,component.vacancy_out];
end
