%% Preamble
clc; clear; close all; 
RGB = orderedcolors("gem");
n = 24;  
wire_width = 4; %um 
orth_spacing = 30; %um 

% Pad population map: true = populated pad, false = missing pad.
% Rows and columns correspond to the row/column calculations used below.
pad_present = true(n,n);
% Example: pad_present(4,7) = false;

% The router numbers pads row-by-row, whereas MATLAB linear indexing is
% column-by-column. Transpose before reshaping to preserve the router IDs.
pad_present_by_id = reshape(pad_present.',[],1);
active_pin_count = nnz(pad_present_by_id);
if active_pin_count == 0
    error("At least one pad must be present.")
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

% col1: Node #, col2: Arc endpoints, col3: capacity, col4: cost, col5: supply 
nodes_list = cell(total_pins+length(tile_nodes)+1,5);
sink = tile_nodes(end)+1; %super sink 

% Set Sink Node # and supply (no edges) 
nodes_list{sink,5} = -active_pin_count;
nodes_list{sink,1} = sink;

nz_cost_array = zeros((n-2)^2*8+4*n-4,1);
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
    end
    nz_cost_ix = nz_cost_ix+4;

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


num_arcs = 0; 
num_nodes = size(nodes_list,1); 
for i = 1:num_nodes
    num_arcs = numel(nodes_list{i,2}) + num_arcs; 
end
clear i nz_cost_ix




%% Run Graph 

% setup mex as to work with cpp 
%mex -setup cpp
%Compile "mcmf_mex.cpp", the mcmf file with the mex header and mainloop
%mex -R2018a mcmf_mex.cpp
%Run the program
routed_arc_list = mcmf_mex(nodes_list,num_nodes,num_arcs); 
% mcmf_mex(nodes_list,num_nodes,num_arcs);


%% Generate Route 

%Preprocess array

%remove arcs with no wires: 
routed_arc_list = routed_arc_list(routed_arc_list(:,3) ~= 0,:);

%remove 0-cost arcs 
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
