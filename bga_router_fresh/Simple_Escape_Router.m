
%% Generate Graph 
%Note: If this graph has no solution, matlab will just freeze

clc; clear; close all; 
RGB = orderedcolors("gem");
n = 10; % Small validation grid; increase after tests pass
pad_diameter = 2; %um, initial conservative circular-pad opening estimate
pad_pitch = 10; %um, pad-center pitch used by the existing coordinate grid
wire_width = 1; %um
wire_spacing = 1; %um
routing_layers = 1; % single-layer vacancy model

trace_pitch = wire_width + wire_spacing;
usable_vacancy_width = pad_diameter;
vacancy_capacity = max(0,floor(usable_vacancy_width/trace_pitch));
if vacancy_capacity == 0
    error("No trace fits a missing-pad opening: pad_diameter=%g, trace_pitch=%g.", ...
        pad_diameter,trace_pitch)
end
if routing_layers ~= 1 || vacancy_capacity > 1
    error(["The current noncrossing vacancy model supports one routing layer " ...
        "and one trace per component. Adjust rules or implement lane splitting."])
end
% This capacity is an initial approximation only. Final rules must account
% for pad shape, copper clearance, manufacturing tolerances, and layer use.
orth_spacing = pad_pitch;

%% Missing-pad test configuration
% Edit this local value directly. BGA_ROUTER_TEST optionally overrides it.
selected_test = "B";
environment_test = string(getenv("BGA_ROUTER_TEST"));
if strlength(environment_test) > 0
    selected_test = environment_test;
end

% pad_present is the authoritative n-by-n physical population map:
% true = populated physical pad; false = missing pad / routing vacancy.
pad_present = true(n,n);
switch upper(selected_test)
    case "A" % No missing pads (original graph topology)
    case "B" % One interior missing pad
        pad_present(5,5) = false;
    case "C" % Multiple separated interior missing pads
        pad_present(3,3) = false;
        pad_present(7,7) = false;
    case "D" % Two adjacent interior missing pads
        pad_present(5,5) = false;
        pad_present(5,6) = false;
    case "E" % Two vertically adjacent interior missing pads
        pad_present(5,5) = false;
        pad_present(6,5) = false;
    case "F" % 2-by-2 rectangular missing-pad block
        pad_present(5:6,5:6) = false;
    case "G" % Unsupported boundary vacancy; must fail clearly
        pad_present(1,5) = false;
    otherwise
        error("Unknown test configuration '%s'. Use A through G.", ...
            selected_test)
end
% General input example (replace the switch above for a custom layout):
% pad_present(sub2ind([n n],[3 5 7],[3 6 7])) = false; % Three pads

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

for i = [sink_nodes(1:end-1)]
    nodes_list{i,5} = 0; 
end
nodes_list{sink,5} = -active_pin_count;
nodes_list{sink,1} = sink;

for pin_n = pin_nodes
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
for tile_n = tile_nodes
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

for sink_n = sink_nodes(1:end-1)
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
        for delta = [0 1;1 0].'
            neighbor = [row col]+delta.';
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
            for corner = corners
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

num_arcs = 0;
num_nodes = size(nodes_list,1);
for i = 1:num_nodes
    num_arcs = numel(nodes_list{i,2}) + num_arcs; 
end
clear i 

test_a_graph_equivalent = false;
if upper(selected_test) == "A"
    assert(num_vacancy_components == 0 && num_nodes == baseline_num_nodes, ...
        "Test A unexpectedly allocated vacancy nodes.")
    assert(num_arcs == baseline_num_arcs && sink == baseline_sink && ...
        active_pin_count == baseline_active_pin_count, ...
        "Test A changed graph size, sink ID, or active-pin count.")
    for baseline_node = 1:baseline_num_nodes
        assert(isequal(nodes_list{baseline_node,2}, ...
            baseline_nodes_list{baseline_node,2}), ...
            "Test A changed outgoing heads for node %d.",baseline_node)
        assert(isequal(nodes_list{baseline_node,3}, ...
            baseline_nodes_list{baseline_node,3}), ...
            "Test A changed capacities for node %d.",baseline_node)
        assert(isequal(nodes_list{baseline_node,4}, ...
            baseline_nodes_list{baseline_node,4}), ...
            "Test A changed costs for node %d.",baseline_node)
        assert(isequal(nodes_list{baseline_node,5}, ...
            baseline_nodes_list{baseline_node,5}), ...
            "Test A changed supply for node %d.",baseline_node)
    end
    test_a_graph_equivalent = true;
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

% The compiled mcmf_mex binary is reused for this proof of concept.
% Setup/compilation are intentionally disabled so the script does not
% rebuild the MEX file on every run.
% mex -setup cpp
% Compile "mcmf_mex.cpp", the mcmf file with the mex header and mainloop:
% mex -R2018a mcmf_mex.cpp
if exist("mcmf_mex","file") ~= 3
    error(["MATLAB cannot find compiled mcmf_mex. Expected project folder: " ...
        "/Users/sarayupraturu/bga_router_fresh"])
end
%Run the program
if upper(selected_test) == "A"
    baseline_routed_arc_list = mcmf_mex(baseline_nodes_list, ...
        baseline_num_nodes,baseline_num_arcs);
end
routed_arc_list = mcmf_mex(nodes_list,num_nodes,num_arcs);
% mcmf_mex(nodes_list,num_nodes,num_arcs);

%% Missing-pad transit diagnostics
% Report only positive-flow arcs as routed arcs. The solver result also
% contains graph arcs whose selected flow is zero.
nonzero_routed_arc_list = ...
    routed_arc_list(routed_arc_list(:,3) ~= 0,:);
total_sink_flow = sum(routed_arc_list(routed_arc_list(:,2) == sink,3));
assert(total_sink_flow <= active_pin_count, ...
    "Total sink flow exceeds active_pin_count.")
source_flow = zeros(active_pin_count,1);
active_ids = pin_nodes(pad_present_by_id);
for active_ix = 1:active_pin_count
    source_flow(active_ix) = sum(routed_arc_list( ...
        routed_arc_list(:,1) == active_ids(active_ix),3));
end
successfully_routed_source_pads = nnz(source_flow > 0);

fprintf('active_pin_count: %d\n',active_pin_count);
fprintf('total graph nodes: %d\n',num_nodes);
fprintf('total graph arcs: %d\n',num_arcs);
fprintf('total positive-flow arcs: %d\n',size(nonzero_routed_arc_list,1));
fprintf('successfully routed source pads: %d\n',successfully_routed_source_pads);
fprintf('total flow reaching sink: %g\n',total_sink_flow);
fprintf('calculated vacancy capacity: %d\n',vacancy_capacity);

used_vacancy_component = false(1,num_vacancy_components);
component_bottleneck_flow = zeros(1,num_vacancy_components);
for component_ix = 1:num_vacancy_components
    component = vacancy_components(component_ix);
    component_nodes = component_node_ids(component);
    associated = ismember(nonzero_routed_arc_list(:,1),component_nodes) | ...
        ismember(nonzero_routed_arc_list(:,2),component_nodes);
    component_arcs = nonzero_routed_arc_list(associated,:);
    bottleneck = routed_arc_list(:,1) == component.vacancy_in & ...
        routed_arc_list(:,2) == component.vacancy_out;
    component_bottleneck_flow(component_ix) = sum(routed_arc_list(bottleneck,3));
    used_vacancy_component(component_ix) = ...
        component_bottleneck_flow(component_ix) > 0;
    assert(component_bottleneck_flow(component_ix) <= vacancy_capacity, ...
        "Vacancy component %d exceeded its bottleneck capacity.",component_ix)
    exterior = unique([component.exterior_nodes{:}]);
    fprintf('vacancy component %d\n',component_ix);
    fprintf('  rows/columns: '); fprintf('(%d,%d) ',component.cells.'); fprintf('\n');
    fprintf('  missing router pin IDs: '); fprintf('%d ',component.pin_ids); fprintf('\n');
    fprintf('  pre-grid IDs: '); fprintf('%d ',component.pre_ids); fprintf('\n');
    fprintf('  post-grid IDs: '); fprintf('%d ',component.post_ids); fprintf('\n');
    fprintf('  N/E/S/W port-in IDs: '); fprintf('%d ',component.port_in_ids.'); fprintf('\n');
    fprintf('  N/E/S/W port-out IDs: '); fprintf('%d ',component.port_out_ids.'); fprintf('\n');
    fprintf('  bottleneck IDs: %d -> %d\n',component.vacancy_in,component.vacancy_out);
    fprintf('  exterior lattice nodes: '); fprintf('%d ',exterior); fprintf('\n');
    fprintf('  bottleneck flow: %g\n',component_bottleneck_flow(component_ix));
    fprintf('  total component flow: %g\n',sum(component_arcs(:,3)));
    fprintf('  used: %s\n',string(used_vacancy_component(component_ix)));
    fprintf('  positive-flow component arcs [tail head flow]:\n');
    disp(component_arcs);
end

if upper(selected_test) == "A"
    baseline_positive = baseline_routed_arc_list( ...
        baseline_routed_arc_list(:,3) ~= 0,:);
    baseline_cost = calculate_routing_cost( ...
        baseline_nodes_list,baseline_routed_arc_list);
    final_cost = calculate_routing_cost(nodes_list,routed_arc_list);
    assert(test_a_graph_equivalent && ...
        size(baseline_positive,1) == size(nonzero_routed_arc_list,1) && ...
        baseline_cost == final_cost, ...
        "Test A routed-flow count or total routing cost changed.")
    fprintf('Test A baseline equivalence: PASS\n');
end

%% Generate Route

    conv_arr = orth_spacing.*[0,-1; 
        -1, -1; 
        -1, 0; 
        0, 0; ]; 


figure; 
 
plot(grid_list_x(pad_present_by_id),grid_list_y(pad_present_by_id),'o', ...
    "color",RGB(2,:),"MarkerFaceColor",RGB(2,:),"MarkerSize",2)
axis equal
xlabel(sprintf('$\\mathrm{\\mu m}$'), 'Interpreter', 'latex')
ylabel(sprintf('$\\mathrm{\\mu m}$'), 'Interpreter', 'latex')
title(sprintf('Routing with wire width: %d$\\mathrm{\\mu m}$ and pad spacing: %d$\\mathrm{\\mu m}$',wire_width,wire_width+orth_spacing),"Interpreter","latex")
% sprintf('Routing with wire width: %d\\mathrm{\\mu m} and pad spacing: %d\\mathrm{\\mu m}')

xlim([-orth_spacing n*orth_spacing]); 
ylim([-orth_spacing n*orth_spacing]);
hold on
% Draw each rectangular missing component as one open region, then overlay
% only the actual positive-flow orthogonal port/grid arcs.
if num_missing_pads > 0
    missing_x = grid_list_x(missing_pin_ids);
    missing_y = grid_list_y(missing_pin_ids);
    plot(missing_x,missing_y,'x',"Color",[0.85 0.1 0.1], ...
        "LineWidth",1.5,"MarkerSize",8)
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
        r0 = min(component.cells(:,1)); r1 = max(component.cells(:,1));
        c0 = min(component.cells(:,2)); c1 = max(component.cells(:,2));
        outline_x = (c0-1)*pad_pitch-pad_diameter/2;
        outline_y = (n-r1)*pad_pitch-pad_diameter/2;
        rectangle('Position',[outline_x outline_y, ...
            (c1-c0)*pad_pitch+pad_diameter, ...
            (r1-r0)*pad_pitch+pad_diameter], ...
            'EdgeColor',[0.85 0.1 0.1],'LineStyle','--','LineWidth',1.5)
        component_nodes = component_node_ids(component);
        associated = (ismember(nonzero_routed_arc_list(:,1),component_nodes) | ...
            ismember(nonzero_routed_arc_list(:,2),component_nodes));
        component_arcs = nonzero_routed_arc_list(associated,:);
        for arc_ix = 1:size(component_arcs,1)
            tail_xy = plot_node_xy(component_arcs(arc_ix,1),:);
            head_xy = plot_node_xy(component_arcs(arc_ix,2),:);
            if all(isfinite([tail_xy head_xy]))
                plot([tail_xy(1) head_xy(1)],[tail_xy(2) head_xy(2)], ...
                    '-','Color',[0.1 0.65 0.2],'LineWidth',2)
            end
        end
    end
end
for tile_n = [tile_nodes sink_nodes(1:end-1)]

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
        % disp(tile_n+","+row+","+col)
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
        in_ix  = find(routed_arc_list(:,1) == tile_d & routed_arc_list(:,2) == tile_n); %inbound
        out_ix = find(routed_arc_list(:,1) == tile_n & routed_arc_list(:,2) == tile_d); %outbound
        pin_ix = find(routed_arc_list(:,1) == pin_d & routed_arc_list(:,2) == tile_n);
        tile_line(1,i) = sum(routed_arc_list(in_ix, 3));  % into tile_n from tile_d
        tile_line(2,i) = sum(routed_arc_list(out_ix, 3)); % out of tile_n into tile_d
        tile_line(3,i) = sum(routed_arc_list(pin_ix, 3)); % out of pin_n into tile_n

        if all(tile_line(1:2,i) ~= 0)
            disp("Alg error: simultaneous flow in and out of node")
        end
        if numel(in_ix) > 1 || numel(out_ix) > 1
            disp("Alg error: Duplicate arcs detected for " +tile_n+","+tile_d)
        end

    end
    
    [wire_ends,wire_connections] = balanced_arc(tile_line,orth_spacing);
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
        point_x = [point_st(1); point_end(1)]; 
        point_y = [point_st(2); point_end(2)]; 
        plot(point_x,point_y,"color",RGB(1,:))
    end
    % clear tile_N tile_W tile_E tile _S tile_adj_arr 
end
hold off

function [coords, pairs] = balanced_arc(edges,d)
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

    corner_coords = [
        0, d;  % NW
        d, d;  % NE
        d, 0;  % SE
        0, 0   % SW
    ];
    if all(edges == 0)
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
    end

    coords = coords.';  % make N×3
    types = coords(:,3);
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
            if size(cells,1) ~= numel(rspan)*numel(cspan) || ...
                    ~all(missing_mask(rspan,cspan),'all')
                error(["Unsupported irregular missing-pad component beginning " ...
                    "at row %d, column %d. Only rectangles are supported."], ...
                    start_r,start_c)
            end
            components(end+1).cells = cells; %#ok<AGROW>
        end
    end
end

function nodes_list = add_directed_arc(nodes_list,tail,head,capacity,cost)
% Append one exact directed arc while keeping parallel metadata aligned.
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

function total_cost = calculate_routing_cost(nodes_list,routed_arc_list)
% Recover objective cost from MATLAB's graph and returned forward flows.
    total_cost = 0;
    for arc_ix = 1:size(routed_arc_list,1)
        flow = routed_arc_list(arc_ix,3);
        if flow == 0
            continue
        end
        tail = routed_arc_list(arc_ix,1);
        head = routed_arc_list(arc_ix,2);
        match = find(nodes_list{tail,2} == head);
        assert(numel(match) == 1, ...
            "Cannot recover a unique cost for arc %d -> %d.",tail,head)
        total_cost = total_cost+flow*nodes_list{tail,4}(match);
    end
end
