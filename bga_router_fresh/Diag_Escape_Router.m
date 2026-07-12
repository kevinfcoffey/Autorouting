%% Preamble
clc; clear; close all; 
RGB = orderedcolors("gem");
n = 20; % Small validation grid; increase after tests pass
wire_width = 4; %um 
orth_spacing = 30; %um 

%% Missing-pad test configuration
selected_test = string(getenv("BGA_ROUTER_TEST"));
if strlength(selected_test) == 0
    selected_test = "B";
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
    otherwise
        error("Unknown test configuration '%s'. Use A, B, C, or D.", ...
            selected_test)
end
% Custom example with several missing pads:
% pad_present(sub2ind([n n],[3 5 7],[3 6 7])) = false;
vacancy_capacity = 1;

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

ocap = floor(orth_spacing/wire_width); %amount of nodes that can pass between 2 pads
dcap = floor(sqrt(2)*(ocap+1)-1); 
pericap = floor(ocap/2); 
ccap = dcap - 2 * pericap; 

[grid_coord_x, grid_coord_y] = meshgrid(0:orth_spacing:(n-1)*orth_spacing,0:orth_spacing:(n-1)*orth_spacing); 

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

% Vacancy nodes are appended after the original sink, preserving all pad,
% six-node tile, sink, and plotting IDs.
num_missing_pads = numel(missing_pin_ids);
vacancy_in_ids = sink + (1:2:2*num_missing_pads);
vacancy_out_ids = sink + (2:2:2*num_missing_pads);
nodes_list = cell(sink + 2*num_missing_pads,5);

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

% Capacity-limited missing-pad routing model. For an interior missing pad,
% the existing pin formulas identify the four directional nodes touching
% its footprint:
%   pin_arc_NW = S node of the northwest inter-pad tile
%   pin_arc_NE = W node of the northeast inter-pad tile
%   pin_arc_SE = N node of the southeast inter-pad tile
%   pin_arc_SW = E node of the southwest inter-pad tile
% These directional nodes already connect to their own tile perimeter and
% CL/CU diagonal structures. Connecting only them avoids shortcuts between
% unrelated tile centers.
%
% Entrance/exit arcs cost 0. The vacancy_in -> vacancy_out bottleneck costs
% 1, so every footprint traversal is charged once and zero-cost circulation
% through a vacancy is discouraged.
base_num_nodes = sink;
base_num_arcs = sum(cellfun(@numel,nodes_list(1:sink,2)));
for missing_ix = 1:num_missing_pads
    missing_pin_n = missing_pin_ids(missing_ix);
    row = ceil(missing_pin_n/n);
    [pin_arc_NW,pin_arc_NE,pin_arc_SE,pin_arc_SW] = deal( ...
        (missing_pin_n-row)*6+total_pins-5-(4+(n-2)*6), ...
        (missing_pin_n-row)*6+total_pins+2-(4+(n-2)*6), ...
        (missing_pin_n-row)*6+total_pins+1, ...
        (missing_pin_n-row)*6+total_pins-4);
    vacancy_directional_nodes = [pin_arc_NW,pin_arc_NE, ...
        pin_arc_SE,pin_arc_SW];
    if any(~ismember(vacancy_directional_nodes,tile_nodes))
        error("Vacancy directional-node mapping failed for missing pin %d.", ...
            missing_pin_n)
    end

    vacancy_in = vacancy_in_ids(missing_ix);
    vacancy_out = vacancy_out_ids(missing_ix);
    for directional_n = vacancy_directional_nodes
        nodes_list{directional_n,2} = ...
            [nodes_list{directional_n,2},vacancy_in];
        nodes_list{directional_n,3} = ...
            [nodes_list{directional_n,3},vacancy_capacity];
        nodes_list{directional_n,4} = [nodes_list{directional_n,4},0];
    end
    nodes_list(vacancy_in,1:5) = {vacancy_in,vacancy_out, ...
        vacancy_capacity,1,0};
    nodes_list(vacancy_out,1:5) = {vacancy_out, ...
        vacancy_directional_nodes, ...
        vacancy_capacity*ones(1,4),zeros(1,4),0};

    % Retain the positive-cost bottleneck in the legacy drawable-arc list.
    nz_cost_array(nz_cost_ix,1:2) = [vacancy_in vacancy_out];
    nz_cost_ix = nz_cost_ix+1;
end
clear missing_ix missing_pin_n directional_n vacancy_directional_nodes
clear vacancy_in vacancy_out row
clear pin_arc_NW pin_arc_NE pin_arc_SE pin_arc_SW


num_arcs = 0; 
num_nodes = size(nodes_list,1); 
for i = 1:num_nodes
    num_arcs = numel(nodes_list{i,2}) + num_arcs; 
end
clear i nz_cost_ix

if num_missing_pads == 0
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
% Preserve every positive-flow arc before legacy plotting removes zero-cost
% internal bookkeeping arcs. Vacancy entrance/exit arcs therefore remain
% available for inspection even though they are not consumed by the old
% tile renderer.
positive_flow_arc_list = routed_arc_list(routed_arc_list(:,3) ~= 0,:);
fprintf('active_pin_count: %d\n',active_pin_count);
fprintf('missing pad count: %d\n',num_missing_pads);
fprintf('missing pad router IDs: '); fprintf('%d ',missing_pin_ids); fprintf('\n');
fprintf('vacancy_capacity: %d\n',vacancy_capacity);
fprintf('total graph nodes: %d\n',num_nodes);
fprintf('total graph arcs: %d\n',num_arcs);
fprintf('number of routed nonzero-flow arcs: %d\n', ...
    size(positive_flow_arc_list,1));

used_missing_pad = false(1,num_missing_pads);
vacancy_bottleneck_flow = zeros(1,num_missing_pads);
for missing_ix = 1:num_missing_pads
    vacancy_in = vacancy_in_ids(missing_ix);
    vacancy_out = vacancy_out_ids(missing_ix);
    associated = ismember(positive_flow_arc_list(:,1), ...
        [vacancy_in vacancy_out]) | ...
        ismember(positive_flow_arc_list(:,2),[vacancy_in vacancy_out]);
    vacancy_arcs = positive_flow_arc_list(associated,:);
    bottleneck = routed_arc_list(:,1) == vacancy_in & ...
        routed_arc_list(:,2) == vacancy_out;
    vacancy_bottleneck_flow(missing_ix) = sum(routed_arc_list(bottleneck,3));
    used_missing_pad(missing_ix) = vacancy_bottleneck_flow(missing_ix) > 0;
    assert(vacancy_bottleneck_flow(missing_ix) <= vacancy_capacity, ...
        "Vacancy bottleneck capacity exceeded for missing pin %d.", ...
        missing_pin_ids(missing_ix))
    fprintf(['missing pin %d: vacancy_in=%d, vacancy_out=%d, ' ...
        'bottleneck flow=%g, used=%s\n'],missing_pin_ids(missing_ix), ...
        vacancy_in,vacancy_out,vacancy_bottleneck_flow(missing_ix), ...
        string(used_missing_pad(missing_ix)));
    fprintf('positive-flow vacancy arcs [tail head flow]:\n');
    disp(vacancy_arcs);
end


%% Generate Route 

% Legacy plotting uses only the original positive-cost geometric arcs.
% Diagnostics above retain the complete positive-flow solution.
routed_arc_list = positive_flow_arc_list;
routed_arc_list(any(~ismember(routed_arc_list(:,1:2),nz_cost_array),2),:) = [];

sink_arc_list = routed_arc_list((routed_arc_list(:,2) == sink),:); 


% 
figure; 

plot(grid_list_x(pad_present_by_id),grid_list_y(pad_present_by_id),'o', ...
    "color",RGB(2,:),"MarkerFaceColor",RGB(2,:),"MarkerSize",2)

xlabel(sprintf('$\\mathrm{\\mu m}$'), 'Interpreter', 'latex')
ylabel(sprintf('$\\mathrm{\\mu m}$'), 'Interpreter', 'latex')
title(sprintf('Routing with wire width: %d$\\mathrm{\\mu m}$ and pad spacing: %d$\\mathrm{\\mu m}$',wire_width,wire_width+orth_spacing),"Interpreter","latex")
% sprintf('Routing with wire width: %d\\mathrm{\\mu m} and pad spacing: %d\\mathrm{\\mu m}')
axis equal
xlim([-orth_spacing n*orth_spacing]); 
ylim([-orth_spacing n*orth_spacing]);

hold on
% Missing pads are red crosses. A green square marks each vacancy whose
% shared bottleneck carries flow. The complete associated arcs remain in
% positive_flow_arc_list for inspection even though the legacy tile renderer
% only consumes its original geometric arc subset.
if num_missing_pads > 0
    missing_x = grid_list_x(missing_pin_ids);
    missing_y = grid_list_y(missing_pin_ids);
    plot(missing_x,missing_y,'x',"Color",[0.85 0.1 0.1], ...
        "LineWidth",1.5,"MarkerSize",8)
    if any(used_missing_pad)
        plot(missing_x(used_missing_pad),missing_y(used_missing_pad),'s', ...
            "Color",[0.1 0.65 0.2],"LineWidth",2,"MarkerSize",11)
    end
    % Overlay positive-flow vacancy connectors toward the four directional
    % tile structures. These short spokes supplement, rather than replace,
    % the existing tile renderer.
    directional_offsets = orth_spacing/2*[-1 1; 1 1; 1 -1; -1 -1];
    for missing_ix = find(used_missing_pad)
        vacancy_in = vacancy_in_ids(missing_ix);
        vacancy_out = vacancy_out_ids(missing_ix);
        missing_pin_n = missing_pin_ids(missing_ix);
        row = ceil(missing_pin_n/n);
        directional_nodes = [ ...
            (missing_pin_n-row)*6+total_pins-5-(4+(n-2)*6), ...
            (missing_pin_n-row)*6+total_pins+2-(4+(n-2)*6), ...
            (missing_pin_n-row)*6+total_pins+1, ...
            (missing_pin_n-row)*6+total_pins-4];
        used_directional = positive_flow_arc_list( ...
            positive_flow_arc_list(:,2) == vacancy_in,1);
        used_directional = unique([used_directional; ...
            positive_flow_arc_list( ...
            positive_flow_arc_list(:,1) == vacancy_out,2)]);
        for direction_ix = find(ismember(directional_nodes,used_directional))
            endpoint = [missing_x(missing_ix) missing_y(missing_ix)] + ...
                directional_offsets(direction_ix,:);
            plot([missing_x(missing_ix) endpoint(1)], ...
                [missing_y(missing_ix) endpoint(2)],'--', ...
                "Color",[0.1 0.65 0.2],"LineWidth",1.5)
        end
    end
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

    % Find how many nodes are entering/leaving any direction
    for i = 1:4 %N E S W
        tile_d = tile_adj_arr(i); 
        pin_d = pin_adj_arr(i); 
        tile_n = tile_list_arr(i); 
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
    if isempty(wire_ends)
        % continue; 
    else
        wire_ends = wire_ends + [grid_list_x(pin_SW),grid_list_y(pin_SW)];
        for i = 1:size(wire_connections,1)
            point_st = wire_ends(wire_connections(i,1),:);
            point_end = wire_ends(wire_connections(i,2),:); 
            point_x = [point_st(1); point_end(1)]; 
            point_y = [point_st(2); point_end(2)]; 
            plot(point_x,point_y,"color",RGB(1,:))
        end
    end
    

% 

    sunk_pins = sink_arc_list(any(sink_arc_list(:,1) == pin_adj_arr,2),1); 
    % disp(grid_list_x(sunk_pins)+","+grid_list_y(sunk_pins))
    sink_points = [wire_ends; [grid_list_x(sunk_pins),grid_list_y(sunk_pins)]]; 


    % Draw wire ends to sinks 
    for coords = sink_points.'
        switch coords(1)
            case near_x
                switch coords(2)
                    case near_y
                        plot([near_x -orth_spacing],[near_y (n)*orth_spacing],"color",RGB(1,:))

                    case far_y
                        plot([near_x -orth_spacing],[far_y -orth_spacing],"color",RGB(1,:))
                    otherwise
                        plot([near_x -orth_spacing],coords(2)*ones(1,2),"color",RGB(1,:))
                end
            case far_x
                switch coords(2)
                    case near_y
                        plot([far_x (n)*orth_spacing],[near_y (n)*orth_spacing],"color",RGB(1,:))
                    case far_y
                        plot([far_x (n)*orth_spacing],[far_y -orth_spacing],"color",RGB(1,:))
                    otherwise
                        plot([far_x (n)*orth_spacing],coords(2)*ones(1,2),"color",RGB(1,:))
                end
            otherwise
                switch coords(2)
                    case near_y
                        plot(coords(1)*ones(1,2),[near_y (n)*orth_spacing],"color",RGB(1,:))
                    case far_y
                        plot(coords(1)*ones(1,2),[far_y -orth_spacing],"color",RGB(1,:))
                end

        end
    end
    clear point_x point_y point_end point_st wire_connections tile_line i coords
end
    %Draw Pins to sinks
    

    



clear tile_N_n tile_E_n tile_S_n tile_W_n tile_arc_N_S tile_arc_S_N tile_arc_W_E tile_arc_E_W 
clear tile_list_arr tile_adj_arr tile_ix tile_row_E_W tile_row_W_E pin_ix out_ix in_ix tile_d pin_d tile_n
clear pin_NW pin_NE pin_SE pin_SW pin_adj_arr row 





hold off





% 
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
