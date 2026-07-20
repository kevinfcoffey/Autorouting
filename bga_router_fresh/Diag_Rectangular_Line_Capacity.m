function [routed_wire_count,solver_graph] = Diag_Rectangular_Line_Capacity( ...
    r,c,pin_radius,wire_width,orth_spacing,pad_present,line_pin_indices)
%DIAG_RECTANGULAR_LINE_CAPACITY Physical diagonal capacity across a line.
% LINE_PIN_INDICES is [row col; row col], defining an infinite line through
% two pins. Sources are boundary tile ports below that line and sinks are
% above it. PIN_RADIUS sets the physical pitch to
% 2*pin_radius+orth_spacing. Every terminal has capacity
% ocap=floor(orth_spacing/wire_width).
% An imbalance is filled by one aggregate fallback-only dummy terminal, so
% it never changes the returned physical wire count.
% Missing pads must form rectangular components. A boundary port whose
% defining pin pair contains a missing pad is omitted. Their shared gate
% capacity is derived from pin_radius, wire_width, and orth_spacing. The
% The first output is the number of wires using physical arcs (not fallback
% arcs). The optional second output is a digraph of the exact nodes and arcs
% supplied to mcmf_mex, with Capacity, Cost, and Supply properties.

narginchk(7,7)
validateattributes(r,{'numeric'},{'scalar','integer','>=',2},mfilename,'r',1)
validateattributes(c,{'numeric'},{'scalar','integer','>=',2},mfilename,'c',2)
validateattributes(pin_radius,{'numeric'},{'scalar','nonnegative','finite'},mfilename,'pin_radius',3)
validateattributes(wire_width,{'numeric'},{'scalar','positive','finite'},mfilename,'wire_width',4)
validateattributes(orth_spacing,{'numeric'},{'scalar','positive','finite'},mfilename,'orth_spacing',5)
validateattributes(pad_present,{'logical','numeric'},{'size',[r c]},mfilename,'pad_present',6)
validateattributes(line_pin_indices,{'numeric'}, ...
    {'size',[2 2],'integer','finite'},mfilename,'line_pin_indices',7)
if any(line_pin_indices(:,1) < 1 | line_pin_indices(:,1) > r | ...
        line_pin_indices(:,2) < 1 | line_pin_indices(:,2) > c)
    error('Diag_Rectangular_Line_Capacity:InvalidLinePins', ...
        'Each line pin index must be within the r-by-c pad map.')
end
if isequal(line_pin_indices(1,:),line_pin_indices(2,:))
    error('Diag_Rectangular_Line_Capacity:DegenerateLine', ...
        'The two line pin indices must be different.')
end
if min(line_pin_indices(:,2)) ~= 1 || max(line_pin_indices(:,2)) ~= c
    warning('Diag_Rectangular_Line_Capacity:LineDoesNotSpanColumns', ...
        ['The selected line does not run from column 1 to column %d. ', ...
         'Routes can go around a finite line segment, so its capacity is ', ...
         'not a complete routing cut.'],c)
end
if ~islogical(pad_present)
    if any(~ismember(pad_present(:),[0 1]))
        error('Diag_Rectangular_Line_Capacity:InvalidPadMap', ...
            'pad_present must contain logical or 0/1 values.')
    end
    pad_present = logical(pad_present);
end
if ~any(pad_present,'all')
    error('Diag_Rectangular_Line_Capacity:NoPads','At least one pad must be present.')
end

pad_pitch = 2*pin_radius+orth_spacing;
line_points = [(line_pin_indices(:,2)-1)*pad_pitch, ...
    (r-line_pin_indices(:,1))*pad_pitch];
ocap = floor(orth_spacing/wire_width);
if ocap < 1
    error('Diag_Rectangular_Line_Capacity:NoChannel', ...
        'orth_spacing must fit at least one wire width.')
end
vacancy_capacity = max(0,floor((2*orth_spacing+2*pin_radius)/wire_width) ...
    - 2*ocap);
diag_spacing = sqrt(2)*orth_spacing+(sqrt(2)-1)*2*pin_radius;
dcap = floor(diag_spacing/wire_width);
pericap = floor(ocap/2);
ccap = dcap-2*pericap;
total_pins = r*c;
tile_count = (r-1)*(c-1);
% Unlike the pad escape router, this graph has no pad nodes. Start the tile
% IDs at one because mcmf_mex requires the first arc node ID to be 0 or 1.
physical_node_count = 6*tile_count;

% Missing-pad openings use one gate per rectangular component. Boundary
% components use only the surrounding directional tile nodes that exist.
missing_components = find_rectangular_missing_components(~pad_present);
component_count = numel(missing_components);
unrouted_node = physical_node_count+2*component_count+1;
nodes_list = cell(unrouted_node,5);
for node_id = 1:unrouted_node
    nodes_list(node_id,:) = {node_id,[],[],[],0};
end

% The six-node tile graph is the same diagonal/orthogonal topology used by
% the existing diagnostic router, generalized from n-by-n to r-by-c.
for tile_row = 1:r-1
    for tile_col = 1:c-1
        ids = tile_ids(tile_row,tile_col);
        [north,east,south,west,cl,cu] = deal(ids(1),ids(2),ids(3),ids(4),ids(5),ids(6));
        nodes_list = add_arc(nodes_list,north,east,pericap,0);
        nodes_list = add_arc(nodes_list,north,west,pericap,0);
        nodes_list = add_arc(nodes_list,north,cl,total_pins*ocap,0);
        if tile_row > 1, nodes_list = add_arc(nodes_list,north,tile_ids(tile_row-1,tile_col,3),ocap,1); end
        nodes_list = add_arc(nodes_list,east,north,pericap,0);
        nodes_list = add_arc(nodes_list,east,south,pericap,0);
        nodes_list = add_arc(nodes_list,east,cl,total_pins*ocap,0);
        if tile_col < c-1, nodes_list = add_arc(nodes_list,east,tile_ids(tile_row,tile_col+1,4),ocap,1); end
        nodes_list = add_arc(nodes_list,south,east,pericap,0);
        nodes_list = add_arc(nodes_list,south,west,pericap,0);
        nodes_list = add_arc(nodes_list,south,cl,total_pins*ocap,0);
        if tile_row < r-1, nodes_list = add_arc(nodes_list,south,tile_ids(tile_row+1,tile_col,1),ocap,1); end
        nodes_list = add_arc(nodes_list,west,north,pericap,0);
        nodes_list = add_arc(nodes_list,west,south,pericap,0);
        nodes_list = add_arc(nodes_list,west,cl,total_pins*ocap,0);
        if tile_col > 1, nodes_list = add_arc(nodes_list,west,tile_ids(tile_row,tile_col-1,2),ocap,1); end
        nodes_list = add_arc(nodes_list,cl,cu,ccap,0);
        for directional_id = ids(1:4)
            nodes_list = add_arc(nodes_list,cu,directional_id,total_pins*ocap,0);
        end
    end
end

for component_ix = 1:component_count
    cells = missing_components(component_ix).cells;
    directional_ids = zeros(0,1);
    for cell_ix = 1:size(cells,1)
        row = cells(cell_ix,1); col = cells(cell_ix,2);
        % NW/NE/SE/SW surrounding tiles exist only when the missing pad is
        % not on that corresponding array boundary.
        if row > 1 && col > 1
            directional_ids(end+1,1) = tile_ids(row-1,col-1,3); %#ok<AGROW>
        end
        if row > 1 && col < c
            directional_ids(end+1,1) = tile_ids(row-1,col,4); %#ok<AGROW>
        end
        if row < r && col < c
            directional_ids(end+1,1) = tile_ids(row,col,1); %#ok<AGROW>
        end
        if row < r && col > 1
            directional_ids(end+1,1) = tile_ids(row,col-1,2); %#ok<AGROW>
        end
    end
    directional_ids = unique(directional_ids,'stable');
    vacancy_in = physical_node_count+2*component_ix-1;
    vacancy_out = vacancy_in+1;
    for directional_id = directional_ids.'
        nodes_list = add_arc(nodes_list,directional_id,vacancy_in,vacancy_capacity,0);
        nodes_list = add_arc(nodes_list,vacancy_out,directional_id,vacancy_capacity,0);
    end
    nodes_list = add_arc(nodes_list,vacancy_in,vacancy_out,vacancy_capacity,1);
end

[source_ids,sink_ids] = classify_boundary_ports();
if isempty(source_ids) || isempty(sink_ids)
    routed_wire_count = 0;
    solver_graph = nodes_list_to_digraph(nodes_list);
    solver_graph = annotate_solver_graph(solver_graph);
    return
end
for source_id = source_ids.'
    nodes_list{source_id,5} = ocap;
end
for sink_id = sink_ids.'
    nodes_list{sink_id,5} = -ocap;
end

% Add one aggregate fallback-only dummy terminal on the short side so the
% MCMF supply and demand totals always balance.
source_flow = numel(source_ids)*ocap;
sink_flow = numel(sink_ids)*ocap;
dummy_source_flow = max(0,sink_flow-source_flow);
dummy_sink_flow = max(0,source_flow-sink_flow);
assert(dummy_source_flow == 0 || dummy_sink_flow == 0, ...
    'Only one aggregate dummy terminal may be needed.')
if dummy_source_flow > 0
    dummy_node = unrouted_node+1;
    nodes_list(dummy_node,:) = {dummy_node,unrouted_node, ...
        dummy_source_flow,0,dummy_source_flow};
elseif dummy_sink_flow > 0
    % The fallback node itself is the aggregate dummy sink. It receives the
    % unmatched real-source capacity but has no physical graph connection.
    nodes_list{unrouted_node,5} = -dummy_sink_flow;
end

% Every real source can choose a costly nonphysical fallback. The penalty is
% larger than the total possible physical cost, so MCMF maximizes physical
% routing before it minimizes ordinary path cost.
unrouted_penalty = (source_flow+1)*(physical_node_count+1);
for source_id = source_ids.'
    nodes_list = add_arc(nodes_list,source_id,unrouted_node,ocap,unrouted_penalty);
end
for sink_id = sink_ids.'
    nodes_list = add_arc(nodes_list,unrouted_node,sink_id,ocap,0);
end
num_nodes = size(nodes_list,1);
num_arcs = sum(cellfun(@numel,nodes_list(:,2)));
solver_graph = nodes_list_to_digraph(nodes_list);
solver_graph = annotate_solver_graph(solver_graph);
if exist('mcmf_mex','file') ~= 3
    error('Diag_Rectangular_Line_Capacity:MissingMexSolver', ...
        'A compatible mcmf_mex binary must be on the MATLAB path.')
end
routed_arcs = mcmf_mex(nodes_list,num_nodes,num_arcs);
fallback_flow = sum(routed_arcs(ismember(routed_arcs(:,1),source_ids) & ...
    routed_arcs(:,2) == unrouted_node,3));
routed_wire_count = source_flow-fallback_flow;

    function ids = tile_ids(tile_row,tile_col,varargin)
        local_ids = ((tile_row-1)*(c-1)+tile_col-1)*6+(1:6);
        if isempty(varargin), ids = local_ids; else, ids = local_ids(varargin{1}); end
    end

    function [sources,sinks] = classify_boundary_ports()
        sources = zeros(0,1); sinks = zeros(0,1);
        for tc = 1:c-1
            [sources,sinks] = classify_port(sources,sinks,tile_ids(1,tc,1),[1 tc;1 tc+1]);
            [sources,sinks] = classify_port(sources,sinks,tile_ids(r-1,tc,3),[r tc;r tc+1]);
        end
        for tr = 1:r-1
            [sources,sinks] = classify_port(sources,sinks,tile_ids(tr,1,4),[tr 1;tr+1 1]);
            [sources,sinks] = classify_port(sources,sinks,tile_ids(tr,c-1,2),[tr c;tr+1 c]);
        end
    end

    function [sources,sinks] = classify_port(sources,sinks,port_id,pins)
        if ~all(pad_present(sub2ind([r c],pins(:,1),pins(:,2))))
            return
        end
        midpoint = [mean((pins(:,2)-1)*pad_pitch),mean((r-pins(:,1))*pad_pitch)];
        delta_x = line_points(2,1)-line_points(1,1);
        if abs(delta_x) < eps(max(abs(line_points(:,1)))+1)
            signed_distance = midpoint(1)-line_points(1,1);
        else
            line_y = line_points(1,2)+(midpoint(1)-line_points(1,1))* ...
                (line_points(2,2)-line_points(1,2))/delta_x;
            signed_distance = midpoint(2)-line_y;
        end
        tolerance = 1e-10*max(1,pad_pitch);
        if signed_distance > tolerance
            sinks(end+1,1) = port_id; %#ok<AGROW>
        elseif signed_distance < -tolerance
            sources(end+1,1) = port_id; %#ok<AGROW>
        end
    end

    function graph = annotate_solver_graph(graph)
        node_types = repmat("Unrouted",numnodes(graph),1);
        directional_types = ["Directional N";"Directional E"; ...
            "Directional S";"Directional W";"CL";"CU"];
        for annotation_tile_row = 1:r-1
            for annotation_tile_col = 1:c-1
                node_types(tile_ids(annotation_tile_row,annotation_tile_col)) = directional_types;
            end
        end
        for annotation_component_ix = 1:component_count
            vacancy_in = physical_node_count+2*annotation_component_ix-1;
            node_types(vacancy_in:vacancy_in+1) = ["Vacancy in";"Vacancy out"];
        end
        if numnodes(graph) > unrouted_node
            node_types(unrouted_node+1:end) = "Dummy source";
        end
        graph.Nodes.NodeType = node_types;
    end
end

function nodes_list = add_arc(nodes_list,tail,head,capacity,cost)
nodes_list{tail,2} = [nodes_list{tail,2},head];
nodes_list{tail,3} = [nodes_list{tail,3},capacity];
nodes_list{tail,4} = [nodes_list{tail,4},cost];
end

function solver_graph = nodes_list_to_digraph(nodes_list)
% Reconstruct the exact directed graph encoded in nodes_list before it is
% passed to mcmf_mex. Edge and node properties retain solver capacities,
% costs, and supplies for inspection or plotting.
num_nodes = size(nodes_list,1);
num_arcs = sum(cellfun(@numel,nodes_list(:,2)));
tails = zeros(num_arcs,1);
heads = zeros(num_arcs,1);
capacities = zeros(num_arcs,1);
costs = zeros(num_arcs,1);
arc_ix = 0;
for node_id = 1:num_nodes
    node_heads = nodes_list{node_id,2};
    node_capacities = nodes_list{node_id,3};
    node_costs = nodes_list{node_id,4};
    node_arc_count = numel(node_heads);
    if node_arc_count == 0
        continue
    end
    arc_range = arc_ix+(1:node_arc_count);
    tails(arc_range) = node_id;
    heads(arc_range) = node_heads(:);
    capacities(arc_range) = node_capacities(:);
    costs(arc_range) = node_costs(:);
    arc_ix = arc_ix+node_arc_count;
end
assert(arc_ix == num_arcs, ...
    'Diag_Rectangular_Line_Capacity:GraphArcCountMismatch', ...
    'The graph reconstruction did not recover every solver arc.')
solver_graph = digraph(tails,heads,costs,num_nodes);
solver_graph.Edges.Capacity = capacities;
solver_graph.Edges.Cost = costs;
solver_graph.Nodes.NodeID = (1:num_nodes).';
solver_graph.Nodes.Supply = cell2mat(nodes_list(:,5));
end

function components = find_rectangular_missing_components(missing_mask)
[r,c] = size(missing_mask);
seen = false(r,c);
components = struct('cells',{});
for row = 1:r
    for col = 1:c
        if ~missing_mask(row,col) || seen(row,col), continue, end
        queue = [row col]; seen(row,col) = true; cells = zeros(0,2);
        while ~isempty(queue)
            cell_rc = queue(1,:); queue(1,:) = [];
            cells(end+1,:) = cell_rc;
            for delta = [-1 0;1 0;0 -1;0 1].'
                rr = cell_rc(1)+delta(1); cc = cell_rc(2)+delta(2);
                if rr>=1 && rr<=r && cc>=1 && cc<=c && missing_mask(rr,cc) && ~seen(rr,cc)
                    seen(rr,cc) = true; queue(end+1,:) = [rr cc];
                end
            end
        end
        rows = min(cells(:,1)):max(cells(:,1)); cols = min(cells(:,2)):max(cells(:,2));
        if size(cells,1) ~= numel(rows)*numel(cols) || ...
                ~all(missing_mask(rows,cols),'all')
            error('Diag_Rectangular_Line_Capacity:NonRectangularVacancy', ...
                'Missing-pad components must be filled rectangles.')
        end
        components(end+1).cells = cells; %#ok<AGROW>
    end
end
end
