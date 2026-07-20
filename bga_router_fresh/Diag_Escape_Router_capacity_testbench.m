%% Rectangular diagonal capacity test bench
% This test bench measures physical wire capacity across an infinite line.
% Fallback units are intentionally excluded by Diag_Rectangular_Line_Capacity.
clc; clear; close all;
addpath(fileparts(fileparts(mfilename('fullpath'))));
addpath(fileparts(mfilename('fullpath')));

r = 3;
c = 3;
wire_width_values = 4;
orth_spacing_values = 20:1:50;
hide_mirrored_vectors = true; % Treat (dr,dc) and (-dr,dc) as row-axis mirrors.

pad_present = true(r,c);
pad_present(2,2) = false; % Interior vacancy: retained as a gated opening.

% Sweep every line from the far/right column to the first/left column.
line_endpoint_pairs = [ ...
    repelem((1:r).',r),repmat(c,r^2,1), ...
    repmat((1:r).',r,1),ones(r^2,1)];
if hide_mirrored_vectors
    row_step = line_endpoint_pairs(:,3)-line_endpoint_pairs(:,1);
    line_endpoint_pairs = line_endpoint_pairs(row_step >= 0,:);
end
case_count = numel(wire_width_values)*numel(orth_spacing_values);
line_count = size(line_endpoint_pairs,1);
results = table('Size',[case_count 19], ...
    'VariableTypes',{'double','double','double','double','double','double','double','double','double','double','double','double','double','string','double','double','double','double','double'}, ...
    'VariableNames',{'wire_width','orth_spacing','dcap','ocap','diag_spacing','min_vacancy_capacity','physical_wires','radius_min', ...
    'radius_max','first_equal_radius','line_capacity_at_first_equal', ...
    'usable_length_at_first_equal','solver_runs','search_status','limiting_radius', ...
    'endpoint_a_row','endpoint_a_col','endpoint_b_row','endpoint_b_col'});
line_sweep_results = table('Size',[case_count*line_count 19], ...
    'VariableTypes',{'double','double','double','double','double','double','double','double','double','double','double','double','double','double','double','double','double','double','string'}, ...
    'VariableNames',{'wire_width','orth_spacing','endpoint_a_row','endpoint_a_col', ...
    'endpoint_b_row','endpoint_b_col','primitive_row_step','primitive_col_step', ...
    'radius_min','radius_max','first_equal_radius','limiting_radius', ...
    'line_capacity','usable_length','physical_wires','min_vacancy_capacity', ...
    'dcap','diag_spacing','search_status'});
case_ix = 0;
line_case_ix = 0;
total_solver_runs = 0;
for wire_width = wire_width_values
    for orth_spacing = orth_spacing_values
        case_ix = case_ix+1;
        ocap = floor(orth_spacing/wire_width);
        radius_min = 0;
        radius_max = 1*orth_spacing;
        limiting_found = false;
        case_solver_runs = 0;
        for line_ix = 1:line_count
            line_pin_indices = [line_endpoint_pairs(line_ix,1:2); ...
                line_endpoint_pairs(line_ix,3:4)];
            primitive_vector = primitive_integer_vector(line_pin_indices);
            [first_equal_radius,limiting_radius,line_capacity,usable_length, ...
                physical_wires,min_vacancy_capacity,dcap,diag_spacing,solver_runs,status] = ...
                find_first_equal_radius_physical(r,c,wire_width,orth_spacing, ...
                pad_present,line_pin_indices,radius_min,radius_max);
            total_solver_runs = total_solver_runs+solver_runs;
            case_solver_runs = case_solver_runs+solver_runs;
            line_case_ix = line_case_ix+1;
            line_sweep_results{line_case_ix,1:18} = [wire_width,orth_spacing, ...
                line_pin_indices(1,:),line_pin_indices(2,:),primitive_vector, ...
                radius_min,radius_max,first_equal_radius,limiting_radius, ...
                line_capacity,usable_length,physical_wires,min_vacancy_capacity, ...
                dcap,diag_spacing];
            line_sweep_results.search_status(line_case_ix) = status;
            if line_ix == 1 || (limiting_radius > radius_min && ...
                    (~limiting_found || limiting_radius > worst_limiting_radius))
                worst_first_equal_radius = first_equal_radius;
                worst_limiting_radius = limiting_radius;
                worst_line_capacity = line_capacity;
                worst_usable_length = usable_length;
                worst_physical_wires = physical_wires;
                worst_min_vacancy_capacity = min_vacancy_capacity;
                worst_dcap = dcap;
                worst_diag_spacing = diag_spacing;
                worst_status = status;
                worst_line_pin_indices = line_pin_indices;
                limiting_found = limiting_radius > radius_min;
            end
        end
        results.wire_width(case_ix) = wire_width;
        results.orth_spacing(case_ix) = orth_spacing;
        results.dcap(case_ix) = worst_dcap;
        results.ocap(case_ix) = ocap;
        results.diag_spacing(case_ix) = worst_diag_spacing;
        results.min_vacancy_capacity(case_ix) = worst_min_vacancy_capacity;
        results.physical_wires(case_ix) = worst_physical_wires;
        results.radius_min(case_ix) = radius_min;
        results.radius_max(case_ix) = radius_max;
        results.first_equal_radius(case_ix) = worst_first_equal_radius;
        results.line_capacity_at_first_equal(case_ix) = worst_line_capacity;
        results.usable_length_at_first_equal(case_ix) = worst_usable_length;
        results.solver_runs(case_ix) = case_solver_runs;
        results.search_status(case_ix) = worst_status;
        results.limiting_radius(case_ix) = worst_limiting_radius;
        results{case_ix,16:19} = [worst_line_pin_indices(1,:),worst_line_pin_indices(2,:)];
    end
end
disp(results)
fprintf('mcmf_mex was run %d times across %d sweep cases.\n', ...
    total_solver_runs,case_count)

first_case = results(1,:);
first_graph_radius = first_case.limiting_radius;
line_pin_indices = [first_case.endpoint_a_row first_case.endpoint_a_col; ...
    first_case.endpoint_b_row first_case.endpoint_b_col];
[~,first_solver_graph] = Diag_Rectangular_Line_Capacity(r,c,first_graph_radius, ...
    first_case.wire_width,first_case.orth_spacing,pad_present,line_pin_indices);
plot_first_solver_graph(first_solver_graph,r,c,first_graph_radius, ...
    first_case.orth_spacing,line_pin_indices,pad_present)

figure('Name','Worst required pin radius by wire width','NumberTitle','off');
hold on; grid on;
plot_radius = results.limiting_radius;
at_minimum = results.limiting_radius == results.radius_min;
plot_radius(at_minimum) = 0;
result_vectors = primitive_vectors_from_endpoints(results.endpoint_a_row, ...
    results.endpoint_a_col,results.endpoint_b_row,results.endpoint_b_col);
vector_catalog = unique([line_sweep_results.primitive_row_step, ...
    line_sweep_results.primitive_col_step],'rows','stable');
gem_colors = orderedcolors("gem");
result_vector_ix = vector_catalog_indices(result_vectors,vector_catalog);
line_vector_ix = vector_catalog_indices([line_sweep_results.primitive_row_step, ...
    line_sweep_results.primitive_col_step],vector_catalog);
higher_at_maximum = results.search_status == "not_reached_in_range";
if any(higher_at_maximum)
    warning('Diag_Escape_Router_capacity_testbench:HigherAtMaximum', ...
        ['Physical wire count remains higher than line capacity at radius_max ' ...
         'for %d sweep case(s). These cases are marked with crosses.'], ...
        nnz(higher_at_maximum))
end
for vector_ix = 1:size(vector_catalog,1)
    vector_color = gem_colors(mod(vector_ix-1,size(gem_colors,1))+1,:);
    rows = result_vector_ix == vector_ix;
    plot(results.orth_spacing(rows & ~higher_at_maximum), ...
        plot_radius(rows & ~higher_at_maximum),'o','LineStyle','none', ...
        'MarkerSize',6,'MarkerFaceColor',vector_color,'MarkerEdgeColor',vector_color, ...
        'HandleVisibility','off');
    if any(rows & higher_at_maximum)
        plot(results.orth_spacing(rows & higher_at_maximum), ...
            results.radius_max(rows & higher_at_maximum),'x','LineStyle','none', ...
            'Color',vector_color,'LineWidth',1.5,'MarkerSize',8, ...
            'HandleVisibility','off');
    end
end
dominant_label_handles = label_vector_points(results.orth_spacing,plot_radius, ...
    results.endpoint_a_row,results.endpoint_a_col,result_vectors,result_vector_ix,gem_colors);
[all_radius_handles,all_label_handles] = plot_all_nonzero_line_radii( ...
    line_sweep_results,line_vector_ix,gem_colors);
xlabel('Orthogonal spacing')
ylabel('Worst required pin radius')
title('Radius required for every far-to-first-column line')
legend_handles = gobjects(0,1);
legend_labels = strings(0,1);
if any(at_minimum)
    legend_handles(end+1,1) = plot(nan,nan,'o','LineStyle','none', ...
        'MarkerSize',6,'MarkerFaceColor',[0.4 0.4 0.4], ...
        'MarkerEdgeColor',[0.4 0.4 0.4]); %#ok<AGROW>
    legend_labels(end+1,1) = "No min";
end
for vector_ix = 1:size(vector_catalog,1)
    if ~any(line_vector_ix == vector_ix & line_sweep_results.limiting_radius > 0)
        continue
    end
    vector_color = gem_colors(mod(vector_ix-1,size(gem_colors,1))+1,:);
    legend_handles(end+1,1) = plot(nan,nan,'o','LineStyle','none', ...
        'MarkerSize',6,'MarkerFaceColor',vector_color, ...
        'MarkerEdgeColor',vector_color); %#ok<AGROW>
    legend_labels(end+1,1) = sprintf('v=(%d,%d)',vector_catalog(vector_ix,:));
end
legend(legend_handles,legend_labels,'Location','best')
label_toggle = uicontrol('Style','checkbox','String','Show endpoint/vector labels', ...
    'Value',true,'Units','normalized','Position',[0.02 0.94 0.28 0.04]);
all_radii_toggle = uicontrol('Style','checkbox','String','Show all nonzero line radii', ...
    'Value',false,'Units','normalized','Position',[0.02 0.89 0.28 0.04]);
set(label_toggle,'Callback',@(control,~) update_line_plot_visibility( ...
    control,all_radii_toggle,dominant_label_handles,all_radius_handles,all_label_handles));
set(all_radii_toggle,'Callback',@(control,~) update_line_plot_visibility( ...
    label_toggle,control,dominant_label_handles,all_radius_handles,all_label_handles));
update_line_plot_visibility(label_toggle,all_radii_toggle, ...
    dominant_label_handles,all_radius_handles,all_label_handles)

function [all_radius_handles,all_label_handles] = plot_all_nonzero_line_radii( ...
    line_sweep_results,vector_ix,gem_colors)
nonzero_rows = line_sweep_results.limiting_radius > 0;
all_radius_handles = gobjects(0,1);
for catalog_ix = 1:max(vector_ix)
    rows = nonzero_rows & vector_ix == catalog_ix;
    if any(rows)
        vector_color = gem_colors(mod(catalog_ix-1,size(gem_colors,1))+1,:);
        all_radius_handles(end+1,1) = plot(line_sweep_results.orth_spacing(rows), ...
            line_sweep_results.limiting_radius(rows),'o','LineStyle','none', ...
            'MarkerSize',4,'MarkerFaceColor',vector_color, ...
            'MarkerEdgeColor',vector_color,'Visible','off','HandleVisibility','off'); %#ok<AGROW>
    end
end
all_label_handles = label_vector_points(line_sweep_results.orth_spacing, ...
    line_sweep_results.limiting_radius,line_sweep_results.endpoint_a_row, ...
    line_sweep_results.endpoint_a_col,[line_sweep_results.primitive_row_step, ...
    line_sweep_results.primitive_col_step],vector_ix,gem_colors);
end

function label_handles = label_vector_points(x,y,endpoint_a_row,endpoint_a_col, ...
    vectors,vector_ix,gem_colors)
nonzero_rows = find(y > 0);
label_handles = gobjects(numel(nonzero_rows),1);
if isempty(nonzero_rows)
    return
end
[~,~,group_ix] = unique([x(nonzero_rows),y(nonzero_rows)],'rows','stable');
offset_step = 0.02*max(1,max(y(nonzero_rows))-min(y(nonzero_rows)));
for label_ix = 1:numel(nonzero_rows)
    row_ix = nonzero_rows(label_ix);
    group_rows = find(group_ix == group_ix(label_ix));
    vertical_offset = (find(group_rows == label_ix,1)-(numel(group_rows)+1)/2)*offset_step;
    vector_color = gem_colors(mod(vector_ix(row_ix)-1,size(gem_colors,1))+1,:);
    label_handles(label_ix) = text(x(row_ix),y(row_ix)+vertical_offset, ...
        sprintf(' A=(%d,%d), v=(%d,%d)',endpoint_a_row(row_ix), ...
        endpoint_a_col(row_ix),vectors(row_ix,:)), ...
        'Color',vector_color,'FontSize',8,'VerticalAlignment','bottom', ...
        'HorizontalAlignment','left');
end
end

function update_line_plot_visibility(label_toggle,all_radii_toggle, ...
    dominant_label_handles,all_radius_handles,all_label_handles)
set(dominant_label_handles(isgraphics(dominant_label_handles)), ...
    'Visible',on_off(label_toggle.Value))
set(all_radius_handles(isgraphics(all_radius_handles)), ...
    'Visible',on_off(all_radii_toggle.Value))
set(all_label_handles(isgraphics(all_label_handles)), ...
    'Visible',on_off(label_toggle.Value && all_radii_toggle.Value))
end

function value = on_off(condition)
if condition
    value = 'on';
else
    value = 'off';
end
end

function vector = primitive_integer_vector(line_pin_indices)
delta = line_pin_indices(2,:)-line_pin_indices(1,:);
vector = delta/gcd(abs(delta(1)),abs(delta(2)));
end

function vectors = primitive_vectors_from_endpoints(a_row,a_col,b_row,b_col)
vectors = zeros(numel(a_row),2);
for row_ix = 1:numel(a_row)
    vectors(row_ix,:) = primitive_integer_vector([a_row(row_ix) a_col(row_ix); ...
        b_row(row_ix) b_col(row_ix)]);
end
end

function vector_ix = vector_catalog_indices(vectors,vector_catalog)
[is_member,vector_ix] = ismember(vectors,vector_catalog,'rows');
assert(all(is_member),'Every plotted vector must be present in the vector catalog.')
end

function radius = graph_radius_for_status(sweep_case)
% Choose the actual radius represented by the first sweep-case result.
switch sweep_case.search_status
    case {"already_lower_at_minimum","equal_at_minimum"}
        radius = sweep_case.radius_min;
    case "not_reached_in_range"
        radius = sweep_case.radius_max;
    otherwise
        radius = sweep_case.first_equal_radius;
end
if isnan(radius)
    radius = sweep_case.radius_min;
end
end

function plot_first_solver_graph(solver_graph,r,c,pin_radius,orth_spacing, ...
    line_pin_indices,pad_present)
% Plot the exact solver graph with the diagnostic router's node palette.
pad_pitch = 2*pin_radius+orth_spacing;
node_xy = solver_graph_coordinates(solver_graph,r,c,pad_pitch,pad_present);
[display_graph,display_xy,source_proxy_ids,sink_proxy_ids] = ...
    add_terminal_proxy_nodes(solver_graph,node_xy,pad_pitch);
figure('Name','Solver graph: first sweep case','NumberTitle','off');
graph_plot = plot(display_graph,'XData',display_xy(:,1),'YData',display_xy(:,2), ...
    'NodeLabel',{},'MarkerSize',4,'NodeColor',[0.3 0.3 0.3], ...
    'EdgeColor',[0.72 0.72 0.72],'ArrowSize',6);
hold on
node_type = display_graph.Nodes.NodeType;
highlight(graph_plot,find(startsWith(node_type,"Directional")), ...
    'NodeColor',[0.95 0.48 0.12],'MarkerSize',4)
highlight(graph_plot,find(node_type == "CL"), ...
    'NodeColor',[0.95 0.35 0.62],'MarkerSize',5)
highlight(graph_plot,find(node_type == "CU"), ...
    'NodeColor',[0.53 0.28 0.72],'MarkerSize',5)
highlight(graph_plot,find(node_type == "Vacancy in"), ...
    'NodeColor',[0.95 0.82 0.10],'MarkerSize',7)
highlight(graph_plot,find(node_type == "Vacancy out"), ...
    'NodeColor',[0.85 0.10 0.10],'MarkerSize',7)
highlight(graph_plot,find(node_type == "Unrouted" | node_type == "Dummy source"), ...
    'NodeColor',[0.3 0.3 0.3],'MarkerSize',6)
highlight(graph_plot,source_proxy_ids, ...
    'NodeColor',[0.10 0.65 0.20],'MarkerSize',8)
highlight(graph_plot,sink_proxy_ids, ...
    'NodeColor',[0.10 0.35 0.90],'MarkerSize',8)

[pad_rows,pad_cols] = find(pad_present);
pad_xy = [(pad_cols-1)*pad_pitch,(r-pad_rows)*pad_pitch];
plot(pad_xy(:,1),pad_xy(:,2),'s','Color',[0.10 0.65 0.20], ...
    'MarkerFaceColor',[0.10 0.65 0.20],'MarkerSize',6,'LineWidth',1)

line_points = [(line_pin_indices(:,2)-1)*pad_pitch, ...
    (r-line_pin_indices(:,1))*pad_pitch];
line_direction = line_points(2,:)-line_points(1,:);
line_direction = line_direction/norm(line_direction);
line_extent = 2*max(r,c)*pad_pitch;
plot(line_points(1,1)+[-line_extent line_extent]*line_direction(1), ...
    line_points(1,2)+[-line_extent line_extent]*line_direction(2), ...
    'k--','LineWidth',1.5)
axis equal
grid on
title('Solver graph for the first sweep case')
xlabel('x')
ylabel('y')
legend([ ...
    plot(nan,nan,'s','Color',[0.10 0.65 0.20],'MarkerFaceColor',[0.10 0.65 0.20]), ...
    plot(nan,nan,'o','Color',[0.95 0.48 0.12],'MarkerFaceColor',[0.95 0.48 0.12]), ...
    plot(nan,nan,'o','Color',[0.95 0.35 0.62],'MarkerFaceColor',[0.95 0.35 0.62]), ...
    plot(nan,nan,'o','Color',[0.53 0.28 0.72],'MarkerFaceColor',[0.53 0.28 0.72]), ...
    plot(nan,nan,'o','Color',[0.95 0.82 0.10],'MarkerFaceColor',[0.95 0.82 0.10]), ...
    plot(nan,nan,'o','Color',[0.85 0.10 0.10],'MarkerFaceColor',[0.85 0.10 0.10]), ...
    plot(nan,nan,'o','Color',[0.10 0.65 0.20],'MarkerFaceColor',[0.10 0.65 0.20]), ...
    plot(nan,nan,'o','Color',[0.10 0.35 0.90],'MarkerFaceColor',[0.10 0.35 0.90]), ...
    plot(nan,nan,'k--','LineWidth',1.5)], ...
    {"Physical pad","Directional","CL","CU","Vacancy in", ...
    "Vacancy out","Source","Sink","Cut line"},'Location','eastoutside')
hold off
end

function [display_graph,display_xy,source_proxy_ids,sink_proxy_ids] = ...
    add_terminal_proxy_nodes(solver_graph,node_xy,pad_pitch)
% Add visual-only external terminal nodes; dummy/fallback nodes are retained
% as-is because they are not physical boundary terminals.
keep_nodes = solver_graph.Nodes.NodeType ~= "Unrouted" & ...
    solver_graph.Nodes.NodeType ~= "Dummy source";
kept_node_ids = find(keep_nodes);
node_id_to_display_id = zeros(numnodes(solver_graph),1);
node_id_to_display_id(kept_node_ids) = 1:numel(kept_node_ids);
node_type = solver_graph.Nodes.NodeType(kept_node_ids);
node_supply = solver_graph.Nodes.Supply(kept_node_ids);
real_terminal_mask = startsWith(node_type,"Directional");
source_ids = find(real_terminal_mask & node_supply > 0);
sink_ids = find(real_terminal_mask & node_supply < 0);
node_count = numel(kept_node_ids);
source_proxy_ids = node_count+(1:numel(source_ids));
sink_proxy_ids = node_count+numel(source_ids)+(1:numel(sink_ids));

end_nodes = solver_graph.Edges.EndNodes;
if iscell(end_nodes) || isstring(end_nodes)
    end_nodes = str2double(end_nodes);
end
keep_edges = keep_nodes(end_nodes(:,1)) & keep_nodes(end_nodes(:,2));
tails = [node_id_to_display_id(end_nodes(keep_edges,1)); source_proxy_ids(:); sink_ids(:)];
heads = [node_id_to_display_id(end_nodes(keep_edges,2)); source_ids(:); sink_proxy_ids(:)];
costs = [solver_graph.Edges.Cost(keep_edges); zeros(numel(source_ids)+numel(sink_ids),1)];
display_graph = digraph(tails,heads,costs,node_count+numel(source_ids)+numel(sink_ids));
display_graph.Nodes.NodeType = [node_type; ...
    repmat("Source",numel(source_ids),1); repmat("Sink",numel(sink_ids),1)];
display_graph.Nodes.Supply = [node_supply; node_supply(source_ids); node_supply(sink_ids)];
display_xy = [node_xy(kept_node_ids,:); zeros(numel(source_ids)+numel(sink_ids),2)];
for source_ix = 1:numel(source_ids)
    display_xy(source_proxy_ids(source_ix),:) = display_xy(source_ids(source_ix),:) + ...
        terminal_outward_offset(node_type(source_ids(source_ix)),pad_pitch);
end
for sink_ix = 1:numel(sink_ids)
    display_xy(sink_proxy_ids(sink_ix),:) = display_xy(sink_ids(sink_ix),:) + ...
        terminal_outward_offset(node_type(sink_ids(sink_ix)),pad_pitch);
end
end

function offset = terminal_outward_offset(directional_type,pad_pitch)
switch directional_type
    case "Directional N", offset = [0 0.35*pad_pitch];
    case "Directional E", offset = [0.35*pad_pitch 0];
    case "Directional S", offset = [0 -0.35*pad_pitch];
    case "Directional W", offset = [-0.35*pad_pitch 0];
    otherwise, error('Unexpected terminal node type: %s',directional_type)
end
end

function node_xy = solver_graph_coordinates(solver_graph,r,c,pad_pitch,pad_present)
node_xy = zeros(numnodes(solver_graph),2);
tile_offsets = pad_pitch*[0.50 0.86; 0.86 0.50; 0.50 0.14; ...
    0.14 0.50; 0.43 0.43; 0.57 0.57];
for tile_row = 1:r-1
    for tile_col = 1:c-1
        tile_ids = ((tile_row-1)*(c-1)+tile_col-1)*6+(1:6);
        tile_origin = [(tile_col-1)*pad_pitch,(r-tile_row-1)*pad_pitch];
        node_xy(tile_ids,:) = tile_origin + tile_offsets;
    end
end
vacancy_ids = find(solver_graph.Nodes.NodeType == "Vacancy in" | ...
    solver_graph.Nodes.NodeType == "Vacancy out");
if ~isempty(vacancy_ids)
    [missing_rows,missing_cols] = find(~pad_present);
    vacancy_center = [mean((missing_cols-1)*pad_pitch), ...
        mean((r-missing_rows)*pad_pitch)];
    for vacancy_ix = 1:numel(vacancy_ids)
        node_xy(vacancy_ids(vacancy_ix),:) = vacancy_center + ...
            [(-1)^vacancy_ix*0.16*pad_pitch,0];
    end
end
fallback_ids = find(solver_graph.Nodes.NodeType == "Unrouted" | ...
    solver_graph.Nodes.NodeType == "Dummy source");
for fallback_ix = 1:numel(fallback_ids)
    node_xy(fallback_ids(fallback_ix),:) = ...
        [c*pad_pitch,(r-fallback_ix)*pad_pitch];
end
end

function [first_radius,limiting_radius,line_capacity,usable_length,physical_wires,min_vacancy_capacity,dcap,diag_spacing,solver_runs,status] = ...
    find_first_equal_radius_physical(r,c,wire_width,orth_spacing, ...
    pad_present,line_pin_indices,radius_min,radius_max)
% Re-solve the router at every tested radius. Results are cached by the
% radius-derived vacancy and diagonal capacities that define the solver graph.
% The logarithmic bracket/bisection assumes the first high-to-nonhigh
% crossover is monotone over the requested search interval.
    wire_cache = containers.Map('KeyType','char','ValueType','double');
    first_radius = NaN;
    limiting_radius = radius_min;
    line_capacity = NaN;
    usable_length = NaN;
    physical_wires = NaN;
    min_vacancy_capacity = 0;
    dcap = NaN;
    diag_spacing = NaN;
    solver_runs = 0;
    [low_wires,low_capacity,low_vacancy,low_usable_length,low_dcap,low_diag_spacing] = ...
        evaluate_radius(radius_min);
    min_vacancy_capacity = low_vacancy;
    low_gap = low_wires-low_capacity;
    if low_gap < 0
        physical_wires = low_wires;
        dcap = low_dcap;
        diag_spacing = low_diag_spacing;
        status = "already_lower_at_minimum";
        return
    end
    if low_gap == 0
        first_radius = radius_min;
        limiting_radius = radius_min;
        line_capacity = low_capacity;
        usable_length = low_usable_length;
        physical_wires = low_wires;
        dcap = low_dcap;
        diag_spacing = low_diag_spacing;
        status = "equal_at_minimum";
        return
    end
    low = radius_min;
    % A zero lower bound cannot be doubled. Seed the first upper trial with
    % a small positive radius after evaluating radius_min exactly.
    high = min(radius_max,max(2*radius_min,1e-8*orth_spacing));
    [high_wires,high_capacity,high_vacancy,~,high_dcap,high_diag_spacing] = ...
        evaluate_radius(high);
    high_gap = high_wires-high_capacity;
    while high < radius_max && high_gap > 0
        low = high;
        high = min(radius_max,2*high);
        [high_wires,high_capacity,high_vacancy,~,high_dcap,high_diag_spacing] = ...
            evaluate_radius(high);
        high_gap = high_wires-high_capacity;
    end
    if high_gap > 0
        limiting_radius = radius_max;
        dcap = high_dcap;
        diag_spacing = high_diag_spacing;
        status = "not_reached_in_range";
        return
    end
    while (high-low)/high > 0.01
        midpoint = (low+high)/2;
        [mid_wires,mid_capacity] = evaluate_radius(midpoint);
        if mid_wires-mid_capacity > 0
            low = midpoint;
        else
            high = midpoint;
        end
    end
    [physical_wires,line_capacity,~,usable_length,dcap,diag_spacing] = ...
        evaluate_radius(high);
    limiting_radius = high;
    if physical_wires == line_capacity
        first_radius = high;
        status = "found_within_1pct";
    else
        first_radius = high;
        status = "crossed_without_equality";
    end

    function [routed_wires,capacity,vacancy,usable_length,dcap,diag_spacing] = evaluate_radius(radius)
        vacancy = max(0,floor((2*orth_spacing+2*radius)/wire_width) ...
            - 2*floor(orth_spacing/wire_width));
        diag_spacing = sqrt(2)*orth_spacing+(sqrt(2)-1)*2*radius;
        dcap = floor(diag_spacing/wire_width);
        cache_key = sprintf('vacancy=%d;dcap=%d',vacancy,dcap);
        if isKey(wire_cache,cache_key)
            routed_wires = wire_cache(cache_key);
        else
            [~,routed_wires] = evalc( ...
                'Diag_Rectangular_Line_Capacity(r,c,radius,wire_width,orth_spacing,pad_present,line_pin_indices)');
            wire_cache(cache_key) = routed_wires;
            solver_runs = solver_runs+1;
        end
        pitch = 2*radius+orth_spacing;
        pin_xy = [(line_pin_indices(:,2)-1)*pitch, ...
            (r-line_pin_indices(:,1))*pitch];
        interior_present_count = count_present_interior_line_points( ...
            line_pin_indices,pad_present);
        endpoint_present_count = nnz(pad_present(sub2ind([r c], ...
            line_pin_indices(:,1),line_pin_indices(:,2))));
        usable_length = max(0,norm(pin_xy(2,:)-pin_xy(1,:)) - ...
            radius*endpoint_present_count - 2*radius*interior_present_count);
        capacity = floor(usable_length/wire_width);
    end
end

function interior_present_count = count_present_interior_line_points( ...
    line_pin_indices,pad_present)
% Count populated integer-grid points strictly between the two line endpoints.
% The primitive row/column step visits every lattice point on the segment.
    start_rc = line_pin_indices(1,:);
    end_rc = line_pin_indices(2,:);
    delta_rc = end_rc-start_rc;
    step_count = gcd(abs(delta_rc(1)),abs(delta_rc(2)));
    if step_count <= 1
        interior_present_count = 0;
        return
    end
    primitive_step = delta_rc/step_count;
    step_ix = (1:step_count-1).';
    interior_rc = start_rc + step_ix.*primitive_step;
    row_count = size(pad_present,1);
    col_count = size(pad_present,2);
    assert(all(interior_rc(:,1) >= 1 & interior_rc(:,1) <= row_count & ...
        interior_rc(:,2) >= 1 & interior_rc(:,2) <= col_count), ...
        'Interior line points must remain inside the pad grid.')
    interior_linear_ix = sub2ind([row_count col_count], ...
        interior_rc(:,1),interior_rc(:,2));
    interior_present_count = nnz(pad_present(interior_linear_ix));
end
