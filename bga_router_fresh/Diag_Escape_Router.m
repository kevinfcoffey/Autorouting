function [grid_points,route_lines,escape_points,debug] = ...
    Diag_Escape_Router(n,wire_width,orth_spacing,pad_present,varargin)
% DIAG_ESCAPE_ROUTER Route a partly populated square pad grid.
% Inputs use the same geometry convention as Kevin's callable v2 router:
% orth_spacing is free edge-to-edge space and pad_pitch is
% wire_width+orth_spacing. pad_present is an n-by-n logical map.
% Missing pads must form interior rectangular four-connected components.
% The optional fifth input is the positive integer capacity of each open
% missing-pad component (default 1).

narginchk(4,5);
validateattributes(n,{'numeric'},{'scalar','integer','>=',2},mfilename,'n',1);
validateattributes(wire_width,{'numeric'},{'scalar','positive','finite'},mfilename,'wire_width',2);
validateattributes(orth_spacing,{'numeric'},{'scalar','positive','finite'},mfilename,'orth_spacing',3);
validateattributes(pad_present,{'logical','numeric'},{'size',[n n]},mfilename,'pad_present',4);
if ~islogical(pad_present)
    if any(~ismember(pad_present(:),[0 1]))
        error('Diag_Escape_Router:InvalidPadMap', ...
            'pad_present must contain only logical or 0/1 values.');
    end
    pad_present = logical(pad_present);
end

vacancy_capacity = 1;
if ~isempty(varargin)
    vacancy_capacity = varargin{1};
end
validateattributes(vacancy_capacity,{'numeric'}, ...
    {'scalar','integer','positive','finite'},mfilename,'vacancy_capacity',5);
if vacancy_capacity ~= 1
    error('Diag_Escape_Router:UnsupportedVacancyCapacity', ...
        'Physical vacancy reconstruction currently supports capacity 1.');
end

pad_pitch = wire_width+orth_spacing;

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

vacancy_components = find_rectangular_missing_components(~pad_present);
num_vacancy_components = numel(vacancy_components);

ocap = floor(orth_spacing/wire_width); %amount of nodes that can pass between 2 pads
dcap = floor(sqrt(2)*(ocap+1)-1); 
pericap = floor(ocap/2); 
ccap = dcap - 2 * pericap; 

[grid_coord_x, grid_coord_y] = meshgrid(0:pad_pitch:(n-1)*pad_pitch,0:pad_pitch:(n-1)*pad_pitch);

grid_list_x = reshape(grid_coord_x.', [], 1);
grid_list_y = flip(reshape(grid_coord_y.', [], 1));
[near_x, far_x, near_y, far_y] = deal(grid_list_x(1),grid_list_x(end),grid_list_y(1),grid_list_y(end));

%% Generate Graph 
%Note: If this graph has no solution, matlab will just freeze

%Diag + Ortho Graph 
pin_nodes = 1:n^2; 
total_pins = length(pin_nodes); 
tile_nodes = total_pins+1:total_pins+(n-1)^2*6; 

sink = tile_nodes(end)+1; %super sink 

num_missing_pads = numel(missing_pin_ids);
vacancy_in_ids = sink + (1:2:2*num_vacancy_components);
vacancy_out_ids = sink + (2:2:2*num_vacancy_components);
nodes_list = cell(sink + 2*num_vacancy_components,5);

% Set Sink Node # and supply (no edges) 
nodes_list{sink,5} = -active_pin_count;
nodes_list{sink,1} = sink;

nz_cost_array = zeros(0,2);
nz_cost_ix = 1; 
for pin_n = pin_nodes
    % Keep the original pin ID so all tile-index formulas remain valid.
    % Missing pads contribute neither supply nor pad-to-routing arcs.
    if ~pad_present_by_id(pin_n)
        nodes_list(pin_n,1:5) = {pin_n,[],[],[],0};
        continue
    end

    row = ceil(pin_n/(n)); 
    col = mod((pin_n-1),n)+1; 
    if any([row,col,row,col] == [1, n, n 1])
            nodes_list(pin_n,1:5) = [{pin_n}... %Pin  
            {sink}...                           %Arc Heads
            {1}...                              %Capacity
            {1}...                              %Cost
            {1}];                               %Supply
            nz_cost_array(nz_cost_ix,1:2) = [pin_n sink]; 
            nz_cost_ix = nz_cost_ix+1; 
            continue
    end
    [pin_arc_NW, pin_arc_NE, pin_arc_SE,  pin_arc_SW] = deal((pin_n-row)*6+total_pins-5-(4+(n-2)*6),(pin_n-row)*6+total_pins+2-(4+(n-2)*6),(pin_n-row)*6+total_pins+1,(pin_n-row)*6+total_pins-4); 
    pin_adj_arr = [ pin_arc_NW, pin_arc_NE, pin_arc_SE,  pin_arc_SW];
    
    
    for pin_adj_ix = pin_adj_arr
            nz_cost_array(nz_cost_ix,1:2) = [pin_n pin_adj_ix];
            nz_cost_ix = nz_cost_ix+1;
    end

    nodes_list(pin_n,1:5) = [{pin_n}... %Pin  
    {pin_adj_arr}...                    %Arc Heads
    {ones(1,length(pin_adj_arr))}...    %Capacity
    {ones(1,length(pin_adj_arr))}...    %Cost
    {1}];                               %Supply
end
clear pin_arc_NW pin_arc_NE pin_arc_SE  pin_arc_SW pin_adj_arr row col pin_n pin_adj_ix

for tile_ix = 1:(n-1)^2
    temp1 = (tile_ix-1)*6+total_pins+(1:6); 
    [tile_N_n,tile_E_n,tile_S_n,tile_W_n,tile_CL_n,tile_CU_n] = deal(temp1(1),temp1(2),temp1(3),temp1(4),temp1(5),temp1(6));
    clear temp1
    [tile_arc_N_S, tile_arc_S_N, tile_arc_W_E, tile_arc_E_W ] = deal(tile_N_n - (4+(n-2)*6),tile_S_n + (4+(n-2)*6),tile_W_n - 8,tile_E_n + (8)); 
    tile_list_arr = [tile_N_n,tile_E_n,tile_S_n,tile_W_n,tile_CL_n,tile_CU_n];
    tile_adj_arr = [tile_arc_N_S, tile_arc_E_W tile_arc_S_N, tile_arc_W_E ]; 
    
    %Find tile row for W_E and E_W arcs to prevent wrapping
    tile_row_W_E = ceil((tile_W_n-total_pins)/(6*(n-1)))-ceil((tile_arc_W_E-total_pins)/(6*(n-1))); 
    tile_row_E_W = ceil((tile_E_n-total_pins)/(6*(n-1)))-ceil((tile_arc_E_W-total_pins)/(6*(n-1)));
    if any(~ismember(tile_adj_arr,tile_nodes(1:end-1))) || any([tile_row_W_E, tile_row_E_W] ~= 0)
        tile_adj_arr(~ismember(tile_adj_arr,tile_nodes(1:end-1))) = sink; 
        if tile_row_W_E ~= 0
            tile_adj_arr(4) = sink; 
        elseif tile_row_E_W ~= 0
            tile_adj_arr(2) = sink;
        end
    end

    for i = tile_list_arr
        switch i
            case tile_N_n
                    nodes_list(i,1:5) = [{i}...                     
                    {[tile_E_n,tile_W_n,tile_CL_n,tile_adj_arr(1)]} ...                     
                    {[pericap,pericap,active_pin_count,ocap]}...           
                    {[0 , 0 , 0, 1]}...                               
                    {0}];             
                    nz_cost_array(nz_cost_ix,1:2) = [i tile_adj_arr(1)];
                    nz_cost_ix = nz_cost_ix+1;
            case tile_E_n
                    nodes_list(i,1:5) = [{i}...                     %Pin  
                    {[tile_N_n,tile_S_n,tile_CL_n,tile_adj_arr(2)]} ...  %Arc Heads                     
                    {[pericap,pericap,active_pin_count,ocap]}...      %Capacity
                    {[0 , 0 , 0, 1]}...                               %Cost
                    {0}]; 
                    nz_cost_array(nz_cost_ix,1:2) = [i tile_adj_arr(2)];
                    nz_cost_ix = nz_cost_ix+1;
            case tile_S_n
                    nodes_list(i,1:5) = [{i}...                     %Pin  
                    {[tile_E_n,tile_W_n,tile_CL_n,tile_adj_arr(3)]} ...  %Arc Heads                     
                    {[pericap,pericap,active_pin_count,ocap]}...      %Capacity
                    {[0 , 0 , 0, 1]}...                               %Cost
                    {0}]; 
                    nz_cost_array(nz_cost_ix,1:2) = [i tile_adj_arr(3)];
                    nz_cost_ix = nz_cost_ix+1;
            case tile_W_n
                    nodes_list(i,1:5) = [{i}...                     %Pin  
                    {[tile_N_n,tile_S_n,tile_CL_n,tile_adj_arr(4)]} ...  %Arc Heads                     
                    {[pericap,pericap,active_pin_count,ocap]}...      %Capacity
                    {[0 , 0 , 0, 1]}...                               %Cost
                    {0}]; 
                    nz_cost_array(nz_cost_ix,1:2) = [i tile_adj_arr(4)];
                    nz_cost_ix = nz_cost_ix+1;
            case tile_CL_n
                    nodes_list(i,1:5) = [{i}...                     %Pin  
                    {tile_CU_n} ...                                 %Arc Heads                     
                    {ccap}...                                       %Capacity
                    {0}...                                          %Cost
                    {0}]; 
            case tile_CU_n
                    nodes_list(i,1:5) = [{i}...                     %Pin  
                    {[tile_list_arr(1:4)]} ...                        %Arc Heads                     
                    {active_pin_count*ones(1,4)}...                 %Capacity
                    {[zeros(1,4)]}...                                    %Cost
                    {0}]; 
        end
    end

        
end
clear tile_N_n tile_E_n tile_S_n tile_W_n tile_CL_n tile_CU_n tile_arc_N_S tile_arc_S_N tile_arc_W_E tile_arc_E_W 
clear tile_list_arr tile_adj_arr tile_ix tile_row_E_W tile_row_W_E

% One shared gate models each connected rectangular opening. All touching
% directional tile nodes connect through that gate, so adjacent missing
% pads do not retain an artificial internal boundary or independent gates.
base_num_nodes = sink;
base_num_arcs = sum(cellfun(@numel,nodes_list(1:sink,2)));
for component_ix = 1:num_vacancy_components
    cells = vacancy_components(component_ix).cells;
    vacancy_directional_nodes = zeros(0,1);
    vacancy_directional_xy = zeros(0,2);
    for cell_ix = 1:size(cells,1)
        row = cells(cell_ix,1);
        col = cells(cell_ix,2);
        missing_pin_n = (row-1)*n+col;
        [pin_arc_NW,pin_arc_NE,pin_arc_SE,pin_arc_SW] = deal( ...
            (missing_pin_n-row)*6+total_pins-5-(4+(n-2)*6), ...
            (missing_pin_n-row)*6+total_pins+2-(4+(n-2)*6), ...
            (missing_pin_n-row)*6+total_pins+1, ...
            (missing_pin_n-row)*6+total_pins-4);
        cell_nodes = [pin_arc_NW;pin_arc_NE;pin_arc_SE;pin_arc_SW];
        cx = (col-1)*pad_pitch;
        cy = (n-row)*pad_pitch;
        cell_xy = [cx-pad_pitch/2 cy+pad_pitch/2; ...
            cx+pad_pitch/2 cy+pad_pitch/2; ...
            cx+pad_pitch/2 cy-pad_pitch/2; ...
            cx-pad_pitch/2 cy-pad_pitch/2];
        vacancy_directional_nodes = [vacancy_directional_nodes;cell_nodes]; %#ok<AGROW>
        vacancy_directional_xy = [vacancy_directional_xy;cell_xy]; %#ok<AGROW>
    end
    [vacancy_directional_nodes,keep] = unique( ...
        vacancy_directional_nodes,'stable');
    vacancy_directional_xy = vacancy_directional_xy(keep,:);
    if any(~ismember(vacancy_directional_nodes,tile_nodes))
        error('Diag_Escape_Router:VacancyMapping', ...
            'Directional-node mapping failed for vacancy component %d.',component_ix)
    end

    vacancy_in = vacancy_in_ids(component_ix);
    vacancy_out = vacancy_out_ids(component_ix);
    for directional_n = vacancy_directional_nodes
        nodes_list = add_directed_arc(nodes_list,directional_n, ...
            vacancy_in,vacancy_capacity,0);
    end
    nodes_list(vacancy_in,1:5) = {vacancy_in,vacancy_out, ...
        vacancy_capacity,1,0};
    nodes_list(vacancy_out,1:5) = {vacancy_out, ...
        vacancy_directional_nodes, ...
        vacancy_capacity*ones(1,numel(vacancy_directional_nodes)), ...
        zeros(1,numel(vacancy_directional_nodes)),0};
    vacancy_components(component_ix).pin_ids = ...
        (cells(:,1)-1)*n+cells(:,2);
    vacancy_components(component_ix).directional_nodes = ...
        vacancy_directional_nodes;
    vacancy_components(component_ix).directional_xy = vacancy_directional_xy;
    vacancy_components(component_ix).vacancy_in = vacancy_in;
    vacancy_components(component_ix).vacancy_out = vacancy_out;
    vacancy_components(component_ix).anchor_xy = ...
        [mean([(min(cells(:,2))-1) (max(cells(:,2))-1)])*pad_pitch, ...
         (n-mean([min(cells(:,1)) max(cells(:,1))]))*pad_pitch];
end
clear component_ix cell_ix cells col keep missing_pin_n directional_n
clear vacancy_directional_nodes vacancy_directional_xy cell_nodes cell_xy cx cy
clear vacancy_in vacancy_out row
clear pin_arc_NW pin_arc_NE pin_arc_SE pin_arc_SW


num_arcs = 0; 
num_nodes = size(nodes_list,1); 
for i = 1:num_nodes
    num_arcs = numel(nodes_list{i,2}) + num_arcs; 
end
clear i nz_cost_ix

if num_vacancy_components == 0
    assert(num_nodes == base_num_nodes, ...
        "No-missing test unexpectedly changed the graph node count.")
    assert(num_arcs == base_num_arcs, ...
        "No-missing test unexpectedly changed the graph arc count.")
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
        assert(all(capacities >= 0 & capacities == fix(capacities)), ...
            "Node %d has an invalid capacity.",node_ix)
        assert(all(costs >= 0 & costs == fix(costs)), ...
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
assert(sum(node_supplies > 0) == active_pin_count && ...
    sum(node_supplies(node_supplies > 0)) == active_pin_count, ...
    "Populated-pad supply does not equal active_pin_count.")
assert(node_supplies(sink) == -active_pin_count && ...
    sum(node_supplies) == 0, ...
    "Total source supply does not equal total sink demand.")
assert(all(cellfun(@(x) ~isempty(x), ...
    nodes_list([vacancy_in_ids vacancy_out_ids],1))), ...
    "At least one vacancy node is missing from nodes_list.")
directed_edges = [all_tails all_heads];
assert(size(unique(directed_edges,"rows"),1) == num_arcs, ...
    "Duplicate directed arcs were detected.")




%% Run Graph 

% Reuse the existing compiled MEX; never rebuild it during a router run.
% mex -setup cpp
%Compile "mcmf_mex.cpp", the mcmf file with the mex header and mainloop
% mex -R2018a mcmf_mex.cpp
if exist("mcmf_mex","file") ~= 3
    error("mcmf_mex is not available. Add the compiled MEX directory to the MATLAB path.")
end
%Run the program
routed_arc_list = mcmf_mex(nodes_list,num_nodes,num_arcs); 
% mcmf_mex(nodes_list,num_nodes,num_arcs);

%% Missing-pad transit diagnostics
positive_flow_arc_list = routed_arc_list(routed_arc_list(:,3) ~= 0,:);
total_sink_flow = sum(positive_flow_arc_list( ...
    positive_flow_arc_list(:,2) == sink,3));
if total_sink_flow ~= active_pin_count
    error('Diag_Escape_Router:IncompleteFlow', ...
        'Solver routed %g of %d populated pads.',total_sink_flow,active_pin_count)
end
component_bottleneck_flow = zeros(1,num_vacancy_components);
used_vacancy_component = false(1,num_vacancy_components);
for component_ix = 1:num_vacancy_components
    component = vacancy_components(component_ix);
    bottleneck = routed_arc_list(:,1) == component.vacancy_in & ...
        routed_arc_list(:,2) == component.vacancy_out;
    component_bottleneck_flow(component_ix) = sum(routed_arc_list(bottleneck,3));
    used_vacancy_component(component_ix) = component_bottleneck_flow(component_ix) > 0;
    assert(component_bottleneck_flow(component_ix) <= vacancy_capacity, ...
        'Vacancy component %d exceeded its bottleneck capacity.',component_ix)
end

%% Generate returned physical geometry
routed_arc_list = positive_flow_arc_list;
geometric_arc_list = routed_arc_list;
geometric_arc_list(~ismember(geometric_arc_list(:,1:2), ...
    nz_cost_array,'rows'),:) = [];
sink_arc_list = geometric_arc_list(geometric_arc_list(:,2) == sink,:);
route_line_rows = zeros(0,4);
escape_point_rows = zeros(0,2);

direct_sink_pins = unique(sink_arc_list( ...
    ismember(sink_arc_list(:,1),pin_nodes),1),'stable');
for k = 1:numel(direct_sink_pins)
    pin_id = direct_sink_pins(k);
    [route_line_rows,escape_point_rows] = append_direct_boundary_escape( ...
        route_line_rows,escape_point_rows,grid_list_x(pin_id), ...
        grid_list_y(pin_id),near_x,far_x,near_y,far_y,pad_pitch);
end

for tile_ix = 1:(n-1)^2

    row = ceil(tile_ix/(n-1)); %this is TILE row 
    temp1 = (tile_ix-1)*6+total_pins+(1:4); 
    [tile_N_n,tile_E_n,tile_S_n,tile_W_n] = deal(temp1(1),temp1(2),temp1(3),temp1(4));
    clear temp1 
    
    [pin_NW, pin_NE, pin_SE, pin_SW] = deal((tile_N_n-total_pins-1)/6+row,(tile_N_n-total_pins-1)/6+row+1,(tile_N_n-total_pins-1)/6+row+n+1,(tile_N_n-total_pins-1)/6+row+n);
    [tile_arc_N_S, tile_arc_S_N, tile_arc_W_E, tile_arc_E_W ] = deal(tile_N_n - (4+(n-2)*6),tile_S_n + (4+(n-2)*6),tile_W_n - 8,tile_E_n + (8)); 
    
    tile_adj_arr = [tile_arc_N_S, tile_arc_E_W tile_arc_S_N, tile_arc_W_E ]; 
    pin_adj_arr = [pin_NW pin_NE pin_SE pin_SW];
    tile_list_arr = [tile_N_n,tile_E_n,tile_S_n,tile_W_n];

    %Remove invalid adjacent tiles
    tile_row_W_E = ceil((tile_W_n-total_pins)/(6*(n-1)))-ceil((tile_arc_W_E-total_pins)/(6*(n-1))); 
    tile_row_E_W = ceil((tile_E_n-total_pins)/(6*(n-1)))-ceil((tile_arc_E_W-total_pins)/(6*(n-1)));
    if any(~ismember(tile_adj_arr,tile_nodes(1:end-1))) || any([tile_row_W_E, tile_row_E_W] ~= 0)
        tile_adj_arr(~ismember(tile_adj_arr,tile_nodes(1:end-1))) = sink; 
        if tile_row_W_E ~= 0
            tile_adj_arr(4) = sink; 
        elseif tile_row_E_W ~= 0
            tile_adj_arr(2) = sink;
        end
    end


    

    tile_line = zeros(3,4); %N E S W
    vacancy_events = zeros(0,3); % component, tile side, endpoint type

    % Find how many nodes are entering/leaving any direction
    for i = 1:4 %N E S W
        tile_d = tile_adj_arr(i); 
        pin_d = pin_adj_arr(i); 
        tile_n = tile_list_arr(i); 
        in_ix  = find(geometric_arc_list(:,1) == tile_d & geometric_arc_list(:,2) == tile_n);
        out_ix = find(geometric_arc_list(:,1) == tile_n & geometric_arc_list(:,2) == tile_d);
        pin_ix = find(geometric_arc_list(:,1) == pin_d & geometric_arc_list(:,2) == tile_n);
        tile_line(1,i) = sum(geometric_arc_list(in_ix, 3));
        tile_line(2,i) = sum(geometric_arc_list(out_ix, 3));
        tile_line(3,i) = sum(geometric_arc_list(pin_ix, 3));
        for component_ix = 1:num_vacancy_components
            component = vacancy_components(component_ix);
            leave_flow = sum(positive_flow_arc_list( ...
                positive_flow_arc_list(:,1) == tile_n & ...
                positive_flow_arc_list(:,2) == component.vacancy_in,3));
            enter_flow = sum(positive_flow_arc_list( ...
                positive_flow_arc_list(:,1) == component.vacancy_out & ...
                positive_flow_arc_list(:,2) == tile_n,3));
            tile_line(2,i) = tile_line(2,i)+leave_flow;
            tile_line(1,i) = tile_line(1,i)+enter_flow;
            if leave_flow > 0
                vacancy_events(end+1,:) = [component_ix i -1]; %#ok<AGROW>
            end
            if enter_flow > 0
                vacancy_events(end+1,:) = [component_ix i 1]; %#ok<AGROW>
            end
        end

        if all(tile_line(1:2,i) ~= 0)
            disp("Alg error: simultaneous flow in and out of node")
        end
        if numel(in_ix) > 1 || numel(out_ix) > 1
            disp("Alg error: Duplicate arcs detected for " +tile_n+","+tile_d)
        end

    end


    [wire_ends,wire_connections,wire_types,wire_sides] = ...
        balanced_arc(tile_line,pad_pitch);
    if ~isempty(wire_ends)
        wire_ends = wire_ends + [grid_list_x(pin_SW),grid_list_y(pin_SW)];
        for i = 1:size(wire_connections,1)
            point_st = wire_ends(wire_connections(i,1),:);
            point_end = wire_ends(wire_connections(i,2),:);
            route_line_rows(end+1,:) = [point_st point_end]; %#ok<AGROW>
        end
        for side_ix = 1:4
            if tile_adj_arr(side_ix) ~= sink
                continue
            end
            for q = find(wire_sides == side_ix & wire_types == -1).'
                [route_line_rows,escape_point_rows] = append_tile_escape( ...
                    route_line_rows,escape_point_rows,wire_ends(q,1), ...
                    wire_ends(q,2),side_ix,pad_pitch);
            end
        end
        for event_ix = 1:size(vacancy_events,1)
            component_ix = vacancy_events(event_ix,1);
            direction_ix = vacancy_events(event_ix,2);
            wanted_type = vacancy_events(event_ix,3);
            component = vacancy_components(component_ix);
            endpoint_candidates = find(wire_sides == direction_ix & ...
                wire_types == wanted_type);
            if isempty(endpoint_candidates)
                error('Diag_Escape_Router:VacancyGeometry', ...
                    'Could not reconstruct component %d at tile %d.', ...
                    component_ix,tile_ix)
            end
            endpoint_ix = endpoint_candidates(end);
            route_line_rows(end+1,:) = [wire_ends(endpoint_ix,:) ...
                component.anchor_xy]; %#ok<AGROW>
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

debug = struct('pad_present',pad_present,'missing_pin_ids',missing_pin_ids, ...
    'vacancy_components',vacancy_components, ...
    'component_bottleneck_flow',component_bottleneck_flow, ...
    'used_vacancy_component',used_vacancy_component, ...
    'active_pin_count',active_pin_count,'num_nodes',num_nodes, ...
    'num_arcs',num_arcs,'positive_flow_arc_list',positive_flow_arc_list);
end

function [coords, pairs, coord_types, coord_sides] = balanced_arc(edges,d)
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
    coord_sides = zeros(0,1);
    coord_types = zeros(0,1);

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

function [route_rows,escape_rows] = append_tile_escape( ...
    route_rows,escape_rows,x1,y1,side_ix,pad_pitch)
switch side_ix
    case 1, x2 = x1; y2 = y1+pad_pitch;
    case 2, x2 = x1+pad_pitch; y2 = y1;
    case 3, x2 = x1; y2 = y1-pad_pitch;
    case 4, x2 = x1-pad_pitch; y2 = y1;
    otherwise, error('Diag_Escape_Router:InvalidSide','Invalid escape side.');
end
route_rows(end+1,:) = [x1 y1 x2 y2];
escape_rows(end+1,:) = [x2 y2];
end

function [route_rows,escape_rows] = append_direct_boundary_escape( ...
    route_rows,escape_rows,x1,y1,near_x,far_x,near_y,far_y,pad_pitch)
if x1 == near_x && y1 == near_y
    x2 = x1; y2 = y1+pad_pitch;
elseif x1 == far_x && y1 == near_y
    x2 = x1; y2 = y1+pad_pitch;
elseif x1 == near_x && y1 == far_y
    x2 = x1; y2 = y1-pad_pitch;
elseif x1 == far_x && y1 == far_y
    x2 = x1; y2 = y1-pad_pitch;
elseif x1 == near_x
    x2 = x1-pad_pitch; y2 = y1;
elseif x1 == far_x
    x2 = x1+pad_pitch; y2 = y1;
elseif y1 == near_y
    x2 = x1; y2 = y1+pad_pitch;
elseif y1 == far_y
    x2 = x1; y2 = y1-pad_pitch;
else
    error('Diag_Escape_Router:NonBoundaryPin','Sink pin is not on the boundary.');
end
route_rows(end+1,:) = [x1 y1 x2 y2];
escape_rows(end+1,:) = [x2 y2];
end

function lines = remove_duplicate_lines(lines)
if isempty(lines), return, end
swap = lines(:,1) > lines(:,3) | ...
    (lines(:,1) == lines(:,3) & lines(:,2) > lines(:,4));
canonical = lines;
canonical(swap,:) = lines(swap,[3 4 1 2]);
[~,keep] = unique(canonical,'rows','stable');
lines = lines(sort(keep),:);
end

function components = find_rectangular_missing_components(missing_mask)
[nr,nc] = size(missing_mask);
visited = false(nr,nc);
components = struct('cells',{});
for start_r = 1:nr
    for start_c = 1:nc
        if ~missing_mask(start_r,start_c) || visited(start_r,start_c), continue, end
        queue = [start_r start_c];
        visited(start_r,start_c) = true;
        cells = zeros(0,2);
        while ~isempty(queue)
            current = queue(1,:); queue(1,:) = [];
            cells(end+1,:) = current; %#ok<AGROW>
            neighbors = current+[-1 0;1 0;0 -1;0 1];
            for neighbor_ix = 1:4
                rr = neighbors(neighbor_ix,1); cc = neighbors(neighbor_ix,2);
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
            error('Diag_Escape_Router:IrregularVacancy', ...
                ['Unsupported irregular missing-pad component beginning at ' ...
                 'row %d, column %d. Only rectangles are supported.'],start_r,start_c)
        end
        components(end+1).cells = cells; %#ok<AGROW>
    end
end
end

function nodes_list = add_directed_arc(nodes_list,tail,head,capacity,cost)
nodes_list{tail,2} = [nodes_list{tail,2},head];
nodes_list{tail,3} = [nodes_list{tail,3},capacity];
nodes_list{tail,4} = [nodes_list{tail,4},cost];
end
