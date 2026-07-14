function results = Test_Ortho_Escape_Router_With_Unrouted()
% Orthogonal missing-pad and explicit-fallback regression tests.
n = 10;
pad_diameter = 2;
pad_pitch = 10;
wire_width = 1;
wire_spacing = 1;

maps = cell(6,1);
maps{1} = true(n,n);
maps{2} = set_missing(true(n,n),[5 5]);
maps{3} = set_missing(true(n,n),[3 3;7 7]);
maps{4} = set_missing(true(n,n),[5 5;5 6]);
maps{5} = set_missing(true(n,n),[5 5;6 5]);
maps{6} = set_missing(true(n,n),[5 5;5 6;6 5;6 6]);
base_names = ["A no missing";"B one missing";"C separated"; ...
    "D horizontal";"E vertical";"F 2-by-2"];
names = strings(0,1);
rows = cell(0,7);
outputs = cell(6,4);

for case_ix = 1:6
    [grid_points,route_lines,escape_points,debug] = call_router( ...
        n,pad_diameter,pad_pitch,wire_width,wire_spacing,maps{case_ix});
    validate_common(grid_points,route_lines,escape_points,debug,maps{case_ix});
    assert(all(debug.component_bottleneck_flow >= 0));
    assert(all(debug.component_bottleneck_flow <= debug.vacancy_capacity));
    outputs(case_ix,:) = {grid_points,route_lines,escape_points,debug};
    [names,rows] = add_summary(names,rows,base_names(case_ix), ...
        route_lines,escape_points,debug);
end

% G-H: existing missing-pad restrictions.
assert_rejected(n,pad_diameter,pad_pitch,wire_width,wire_spacing, ...
    [1 5],'Boundary missing pads are not supported');
assert_rejected(n,pad_diameter,pad_pitch,wire_width,wire_spacing, ...
    [5 5;5 6;6 5],'Only rectangles are supported');

% I: baseline invariants from the original orthogonal lattice graph.
grid_points = outputs{1,1}; route_lines = outputs{1,2};
escape_points = outputs{1,3}; debug = outputs{1,4};
expected_grid = make_expected_grid(n,pad_pitch);
expected_physical_nodes = n^2+(n+1)^2+1;
expected_physical_arcs = 4*n^2+4*(n-1)^2+4*n;
assert(isequal(grid_points{:,:},expected_grid));
assert(debug.physical_num_nodes == expected_physical_nodes);
assert(debug.physical_num_arcs == expected_physical_arcs);
assert(debug.routing_complete && debug.num_unrouted == 0);
assert(debug.active_pin_count == n^2 && isempty(debug.unrouted_arc_list));
assert(height(escape_points) == debug.num_routed);
[names,rows] = add_summary(names,rows,"I baseline invariants", ...
    route_lines,escape_points,debug);

% J: deterministic fallback without guessing a congested spacing.
forced_ids = [55 56];
options = struct('test_force_unrouted_pin_ids',forced_ids);
warning_state = warning('off','Ortho_Escape_Router:UnroutedPins');
warning_cleanup = onCleanup(@() warning(warning_state));
[grid_points,route_lines,escape_points,debug] = ...
    Ortho_Escape_Router_With_Unrouted(n,pad_diameter,pad_pitch, ...
    wire_width,wire_spacing,true(n,n),1,options);
validate_common(grid_points,route_lines,escape_points,debug,true(n,n));
assert(~debug.routing_complete && debug.num_unrouted >= 2);
assert(all(ismember(forced_ids,debug.unrouted_pin_ids)));
assert(~isempty(route_lines) && ~isempty(escape_points));
assert(debug.unrouted_flow == debug.num_unrouted);
[names,rows] = add_summary(names,rows,"J deterministic fallback", ...
    route_lines,escape_points,debug);

% K: normally routable physical paths beat fallback.
priority_debug = outputs{1,4};
assert(priority_debug.routing_complete && priority_debug.num_unrouted == 0);
assert(isempty(priority_debug.unrouted_arc_list));
assert(priority_debug.unrouted_penalty > ...
    priority_debug.active_pin_count*priority_debug.physical_num_nodes);
[names,rows] = add_summary(names,rows,"K fallback priority", ...
    outputs{1,2},outputs{1,3},priority_debug);

% L: bookkeeping arcs never become coordinate geometry.
assert(isequal(route_lines.Properties.VariableNames,{'x1','y1','x2','y2'}));
assert(all(isfinite(route_lines{:,:}),'all'));
assert(all(isfinite(escape_points{:,:}),'all'));
assert(height(escape_points) == debug.num_routed);
assert(~any(strcmp('node_id',route_lines.Properties.VariableNames)));
[names,rows] = add_summary(names,rows,"L bookkeeping geometry", ...
    route_lines,escape_points,debug);

% M: per-active-pad outgoing and fallback flow.
for active_ix = 1:numel(debug.active_pin_ids)
    pin_id = debug.active_pin_ids(active_ix);
    outgoing = sum(debug.positive_flow_arc_list( ...
        debug.positive_flow_arc_list(:,1) == pin_id,3));
    fallback = sum(debug.positive_flow_arc_list( ...
        debug.positive_flow_arc_list(:,1) == pin_id & ...
        debug.positive_flow_arc_list(:,2) == debug.unrouted_node,3));
    assert(outgoing == 1);
    if ismember(pin_id,debug.unrouted_pin_ids)
        assert(fallback == 1);
    else
        assert(fallback == 0);
    end
end
[names,rows] = add_summary(names,rows,"M per-pad accounting", ...
    route_lines,escape_points,debug);

% N: valid rectangular vacancy plus unrelated forced fallback.
interaction_map = set_missing(true(n,n),[5 5;5 6;6 5;6 6]);
interaction_options = struct('test_force_unrouted_pin_ids',11);
[grid_points,route_lines,escape_points,debug] = ...
    Ortho_Escape_Router_With_Unrouted(n,pad_diameter,pad_pitch, ...
    wire_width,wire_spacing,interaction_map,1,interaction_options);
validate_common(grid_points,route_lines,escape_points,debug,interaction_map);
assert(numel(debug.vacancy_components) == 1);
assert(all(debug.component_bottleneck_flow >= 0));
assert(all(debug.component_bottleneck_flow <= debug.vacancy_capacity));
assert(ismember(11,debug.unrouted_pin_ids));
assert(debug.num_routed+debug.num_unrouted == debug.active_pin_count);
[names,rows] = add_summary(names,rows,"N vacancy and fallback", ...
    route_lines,escape_points,debug);

results = cell2table(rows,'VariableNames', ...
    {'active_pads','routed_pads','unrouted_pads','routing_complete', ...
    'route_line_count','escape_point_count','vacancy_components_used'});
results = addvars(results,names,'Before',1,'NewVariableNames','case_name');
clear warning_cleanup
end

function [grid_points,route_lines,escape_points,debug] = call_router( ...
    n,pad_diameter,pad_pitch,wire_width,wire_spacing,pad_present)
[grid_points,route_lines,escape_points,debug] = ...
    Ortho_Escape_Router_With_Unrouted(n,pad_diameter,pad_pitch, ...
    wire_width,wire_spacing,pad_present);
end

function validate_common(grid_points,route_lines,escape_points,debug,pad_present)
assert(height(grid_points) == nnz(pad_present));
assert(debug.active_pin_count == nnz(pad_present));
assert(debug.num_routed+debug.num_unrouted == debug.active_pin_count);
assert(debug.total_sink_flow == debug.active_pin_count);
assert(debug.unrouted_flow == debug.num_unrouted);
assert(debug.unrouted_to_sink_flow == debug.num_unrouted);
assert(all(debug.source_flow == 1));
assert(all(isfinite(route_lines{:,:}),'all'));
assert(all(isfinite(escape_points{:,:}),'all'));
assert(height(unique(escape_points,'rows')) == height(escape_points));
assert(height(escape_points) == debug.num_routed);
end

function [names,rows] = add_summary(names,rows,name,route_lines,escape_points,debug)
names(end+1,1) = name;
rows(end+1,:) = {debug.active_pin_count,debug.num_routed, ...
    debug.num_unrouted,debug.routing_complete,height(route_lines), ...
    height(escape_points),nnz(debug.used_vacancy_component)};
end

function pad_present = set_missing(pad_present,cells)
pad_present(sub2ind(size(pad_present),cells(:,1),cells(:,2))) = false;
end

function expected = make_expected_grid(n,pad_pitch)
[x,y] = meshgrid(0:pad_pitch:(n-1)*pad_pitch);
expected = [reshape(x.',[],1),flip(reshape(y.',[],1))];
end

function assert_rejected(n,pad_diameter,pad_pitch,wire_width,wire_spacing, ...
    cells,message_fragment)
pad_present = set_missing(true(n,n),cells);
try
    Ortho_Escape_Router_With_Unrouted(n,pad_diameter,pad_pitch, ...
        wire_width,wire_spacing,pad_present);
catch ME
    assert(contains(ME.message,message_fragment), ...
    ['Expected an error containing "%s", but MATLAB returned:\n' ...
     'Identifier: %s\nMessage: %s'], ...
    message_fragment,ME.identifier,ME.message);
    return
end
error('Expected invalid missing-pad map to be rejected.');
end
