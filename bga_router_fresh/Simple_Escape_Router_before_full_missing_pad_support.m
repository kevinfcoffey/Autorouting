
%% Generate Graph 
%Note: If this graph has no solution, matlab will just freeze

clc; clear; close all; 
RGB = orderedcolors("gem");
n = 40;  % Small proof-of-concept grid
wire_width = 1; %um
% Use an explicit positive spacing for the n=10 test. The original formula
% n/2*wire_width-8 would produce a negative spacing and capacity at n=10.
orth_spacing = 10; %um

% Pad population map: true = populated pad, false = missing pad.
% Rows and columns correspond to the row/column calculations used below.
pad_present = true(n,n);
pad_present(5,5) = false; % Controlled interior routing vacancy

% Proof-of-concept capacity of every directed arc entering or leaving the
% missing-pad transit node. This is an arc capacity, not a total node limit.
vacancy_capacity = 1;

% The router numbers pads row-by-row, whereas MATLAB linear indexing is
% column-by-column. Transpose before reshaping to preserve the router IDs.
pad_present_by_id = reshape(pad_present.',[],1);
active_pin_count = nnz(pad_present_by_id);
if active_pin_count == 0
    error("At least one pad must be present.")
end

missing_pin_ids = find(~pad_present_by_id).';
if numel(missing_pin_ids) ~= 1
    error("This proof of concept expects exactly one missing pad.")
end
missing_pin_id = missing_pin_ids(1);

% A vacancy must be interior so that all four surrounding lattice nodes
% exist as ordinary tile nodes rather than perimeter sink nodes.
missing_row = ceil(missing_pin_id/n);
missing_col = mod(missing_pin_id-1,n)+1;
if missing_row == 1 || missing_row == n || ...
        missing_col == 1 || missing_col == n
    error("The missing pad must be an interior pad.")
end



ocap = floor(orth_spacing/wire_width); %amount of nodes that can pass between 2 pads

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
nodes_list = cell(length(pin_nodes)+length(tile_nodes)+length(sink_nodes),5);
sink = sink_nodes(end); %super sink 

total_pins = length(pin_nodes); 

for i = [sink_nodes(1:end-1)]
    nodes_list{i,5} = 0; 
end
nodes_list{sink,5} = -active_pin_count;
nodes_list{sink,1} = sink;

for pin_n = pin_nodes
    % Preserve every geometric pin ID. A missing pad has zero supply, but
    % its existing pin node becomes a transit node connected to all four
    % surrounding lattice nodes by zero-cost vacancy arcs.
    if ~pad_present_by_id(pin_n)
        row = ceil(pin_n/n);
        pin_arc_NW = pin_n+n^2+(row-1);
        pin_arc_SW = pin_arc_NW+(n+1);
        pin_arc_NE = pin_arc_NW+1;
        pin_arc_SE = pin_arc_SW+1;
        vacancy_tile_nodes = [pin_arc_NW, pin_arc_NE, ...
            pin_arc_SE, pin_arc_SW];

        nodes_list(pin_n,1:5) = {pin_n, ...
            vacancy_tile_nodes, ...
            vacancy_capacity*ones(1,4), ...
            zeros(1,4), ...
            0};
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

% Add the reverse half of every vacancy connection. The pin loop above
% created missing-pin -> tile arcs. These appended arcs create tile ->
% missing-pin travel, allowing flow to enter the vacant pad area, cross its
% transit node, and leave through a different surrounding tile node.
% This section must remain before num_arcs is calculated.
for missing_pin_n = missing_pin_ids
    row = ceil(missing_pin_n/n);
    pin_arc_NW = missing_pin_n+n^2+(row-1);
    pin_arc_SW = pin_arc_NW+(n+1);
    pin_arc_NE = pin_arc_NW+1;
    pin_arc_SE = pin_arc_SW+1;
    vacancy_tile_nodes = [pin_arc_NW, pin_arc_NE, ...
        pin_arc_SE, pin_arc_SW];

    if any(~ismember(vacancy_tile_nodes,tile_nodes))
        error("Vacancy arcs require four interior tile nodes.")
    end

    for vacancy_tile_n = vacancy_tile_nodes
        nodes_list{vacancy_tile_n,2} = ...
            [nodes_list{vacancy_tile_n,2}, missing_pin_n];
        nodes_list{vacancy_tile_n,3} = ...
            [nodes_list{vacancy_tile_n,3}, vacancy_capacity];
        nodes_list{vacancy_tile_n,4} = ...
            [nodes_list{vacancy_tile_n,4}, 0];
    end
end
clear missing_pin_n vacancy_tile_n vacancy_tile_nodes
clear pin_arc_NW pin_arc_NE pin_arc_SE pin_arc_SW row

num_arcs = 0;
num_nodes = size(nodes_list,1);
for i = 1:num_nodes
    num_arcs = numel(nodes_list{i,2}) + num_arcs; 
end
clear i 




%% Run Graph

% The compiled mcmf_mex binary is reused for this proof of concept.
% Setup/compilation are intentionally disabled so the script does not
% rebuild the MEX file on every run.
% mex -setup cpp
% Compile "mcmf_mex.cpp", the mcmf file with the mex header and mainloop:
%mex -R2018a mcmf_mex.cpp
%Run the program
routed_arc_list = mcmf_mex(nodes_list,num_nodes,num_arcs);
% mcmf_mex(nodes_list,num_nodes,num_arcs);

%% Missing-pad transit diagnostics
% Report only positive-flow arcs as routed arcs. The solver result also
% contains graph arcs whose selected flow is zero.
nonzero_routed_arc_list = ...
    routed_arc_list(routed_arc_list(:,3) ~= 0,:);
uses_missing_pad = ...
    nonzero_routed_arc_list(:,1) == missing_pin_id | ...
    nonzero_routed_arc_list(:,2) == missing_pin_id;
used_missing_pad = any(uses_missing_pad);
routed_arcs_using_missing_pad = ...
    nonzero_routed_arc_list(uses_missing_pad,:);

fprintf('active_pin_count: %d\n',active_pin_count);
fprintf('missing pad router pin ID: %d\n',missing_pin_id);
fprintf('number of routed nonzero-flow arcs: %d\n', ...
    size(nonzero_routed_arc_list,1));
fprintf('used_missing_pad: %s\n',string(used_missing_pad));
fprintf('routed arcs using missing-pad node [tail head flow]:\n');
disp(routed_arcs_using_missing_pad);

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
