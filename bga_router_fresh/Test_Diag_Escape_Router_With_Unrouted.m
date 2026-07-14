function results = Test_Diag_Escape_Router_With_Unrouted()
% Regression and fallback-accounting tests for the diagonal router.
n = 10;
wire_width = 4;
orth_spacing = 30;

case_names = strings(0,1);
summaries = cell(0,7);

maps = cell(6,1);
maps{1} = true(n,n);                                      % A
maps{2} = set_missing(true(n,n),[5 5]);                   % B
maps{3} = set_missing(true(n,n),[3 3;7 7]);               % C
maps{4} = set_missing(true(n,n),[5 5;5 6]);               % D
maps{5} = set_missing(true(n,n),[5 5;6 5]);               % E
maps{6} = set_missing(true(n,n),[5 5;5 6;6 5;6 6]);       % F
base_names = ["A no missing";"B one missing";"C separated"; ...
    "D horizontal";"E vertical";"F 2-by-2"];

base_outputs = cell(6,4);
for case_ix = 1:6
    [grid_points,route_lines,escape_points,debug] = ...
        Diag_Escape_Router_With_Unrouted( ...
        n,wire_width,orth_spacing,maps{case_ix});
    validate_common(grid_points,route_lines,escape_points,debug,maps{case_ix});
    base_outputs(case_ix,:) = {grid_points,route_lines,escape_points,debug};
    [case_names,summaries] = append_summary( ...
        case_names,summaries,base_names(case_ix),route_lines,escape_points,debug);
end

% G-H: invalid missing-pad shapes are still rejected before native solving.
assert_rejected(n,wire_width,orth_spacing,[1 5], ...
    'Boundary missing pads are not supported');
assert_rejected(n,wire_width,orth_spacing,[5 5;5 6;6 5], ...
    'Only rectangles are supported');

% I: fully routable accounting. Equal-cost solutions need not return paths
% or endpoints in identical order.
route_lines = base_outputs{1,2};
escape_points = base_outputs{1,3};
debug = base_outputs{1,4};

% Confirm that every pad was physically routed.
assert(debug.routing_complete, ...
    'The fully routable case was reported as incomplete.');

assert(debug.num_unrouted == 0, ...
    'The fully routable case unexpectedly rejected pads.');

assert(debug.num_routed == debug.active_pin_count, ...
    'The routed-pad count does not equal the active-pad count.');

assert(isempty(debug.unrouted_arc_list), ...
    'Fallback arcs carried flow in the fully routable case.');

assert(debug.total_sink_flow == debug.active_pin_count, ...
    'Total sink flow does not equal the active-pad count.');

% Run the original router for baseline comparison.
[baseline_grid, ~, baseline_escapes] = ...
    Diag_Escape_Router(n, wire_width, orth_spacing, true(n,n));

% The physical input grid should remain identical.
assert(isequal(baseline_grid, base_outputs{1,1}), ...
    'The fallback router changed the baseline pad coordinates.');

% Do not require identical paths or endpoint coordinates because the solver
% may choose a different equal-cost solution.
assert(height(escape_points) == height(baseline_escapes), ...
    ['The original and fallback routers returned different numbers of ' ...
     'successful escape endpoints.']);

assert(height(escape_points) == debug.num_routed, ...
    'Escape-point count does not equal the number of routed pads.');

assert(all(isfinite(route_lines{:,:}), 'all'), ...
    'The fallback router returned nonfinite route geometry.');

assert(all(isfinite(escape_points{:,:}), 'all'), ...
    'The fallback router returned nonfinite escape-point geometry.');

assert(height(unique(escape_points, 'rows')) == height(escape_points), ...
    'The fallback router returned duplicate escape points.');

assert(debug.num_routed + debug.num_unrouted == ...
       debug.active_pin_count, ...
    'Routed and unrouted counts do not account for every active pad.');

[case_names, summaries] = append_summary( ...
    case_names, summaries, "I full accounting", ...
    route_lines, escape_points, debug);

% J: deterministic congestion. Disabling all physical source capacities for
% two active pins proves fallback without guessing a spacing threshold.
forced_ids = [55 56];
options = struct('test_force_unrouted_pin_ids',forced_ids);
warning_state = warning('off','Diag_Escape_Router:UnroutedPins');
warning_cleanup = onCleanup(@() warning(warning_state));
[grid_points,route_lines,escape_points,debug] = ...
    Diag_Escape_Router_With_Unrouted( ...
    n,wire_width,orth_spacing,true(n,n),1,options);
validate_common(grid_points,route_lines,escape_points,debug,true(n,n));
assert(~debug.routing_complete && debug.num_unrouted > 0);
assert(all(ismember(forced_ids,debug.unrouted_pin_ids)));
assert(debug.num_routed+debug.num_unrouted == debug.active_pin_count);
assert(debug.unrouted_flow == debug.num_unrouted);
[case_names,summaries] = append_summary( ...
    case_names,summaries,"J deterministic congestion",route_lines,escape_points,debug);

% K: a normal physical solution is selected despite its nonzero cost.
priority_debug = base_outputs{1,4};
assert(priority_debug.routing_complete && priority_debug.num_unrouted == 0);
assert(priority_debug.unrouted_penalty > ...
    priority_debug.active_pin_count*priority_debug.physical_num_nodes);
[case_names,summaries] = append_summary(case_names,summaries, ...
    "K fallback priority",base_outputs{1,2},base_outputs{1,3},priority_debug);

% L: bookkeeping arcs never become physical geometry.
assert(all(isfinite(route_lines{:,:}),'all'));
assert(isequal(route_lines.Properties.VariableNames,{'x1','y1','x2','y2'}));
assert(~any(strcmp('node_id',route_lines.Properties.VariableNames)));
assert(height(escape_points) == debug.num_routed);
[case_names,summaries] = append_summary( ...
    case_names,summaries,"L rejection geometry",route_lines,escape_points,debug);

% M: per-pad outgoing and fallback accounting.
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
[case_names,summaries] = append_summary( ...
    case_names,summaries,"M per-pad accounting",route_lines,escape_points,debug);

% N: rectangular vacancy and fallback interaction.
interaction_map = set_missing(true(n,n),[5 5;5 6;6 5;6 6]);
interaction_options = struct('test_force_unrouted_pin_ids',11);
[grid_points,route_lines,escape_points,debug] = ...
    Diag_Escape_Router_With_Unrouted(n,wire_width,orth_spacing, ...
    interaction_map,1,interaction_options);
validate_common( ...
    grid_points, ...
    route_lines, ...
    escape_points, ...
    debug, ...
    interaction_map);

% Confirm that the rectangular missing-pad component was created.
assert(numel(debug.vacancy_components) == 1, ...
    'Expected exactly one connected 2-by-2 vacancy component.');

assert(numel(debug.used_vacancy_component) == 1, ...
    'Vacancy usage array does not match the component count.');

% The vacancy may or may not be selected by the optimal solution, but it
% must never exceed its capacity.
assert(all(debug.component_bottleneck_flow >= 0), ...
    'Vacancy bottleneck flow cannot be negative.');

assert(all(debug.component_bottleneck_flow <= 1), ...
    'Vacancy component exceeded its capacity of one.');

% Pin 11 was deliberately forced onto the fallback path.
assert(debug.num_unrouted >= 1, ...
    'The forced-unrouted test did not reject any pads.');

assert(ismember(11, debug.unrouted_pin_ids), ...
    'Forced-unrouted pin 11 was not reported as unrouted.');

assert(debug.num_routed + debug.num_unrouted == ...
       debug.active_pin_count, ...
    'Routed and unrouted counts do not account for every active pad.');
[case_names,summaries] = append_summary( ...
    case_names,summaries,"N vacancy and rejection",route_lines,escape_points,debug);

results = cell2table(summaries,'VariableNames', ...
    {'active_pads','routed_pads','unrouted_pads','routing_complete', ...
    'route_line_count','escape_point_count','vacancy_components_used'});
results = addvars(results,case_names,'Before',1,'NewVariableNames','case_name');
clear warning_cleanup
end

function validate_common(grid_points,route_lines,escape_points,debug,pad_present)
assert(height(grid_points) == nnz(pad_present));
assert(debug.active_pin_count == nnz(pad_present));
assert(all(isfinite(route_lines{:,:}),'all'));
assert(all(isfinite(escape_points{:,:}),'all'));
assert(height(unique(escape_points,'rows')) == height(escape_points));
assert(debug.num_routed+debug.num_unrouted == debug.active_pin_count);
assert(debug.unrouted_flow == debug.num_unrouted);
assert(debug.total_sink_flow == debug.active_pin_count);
assert(debug.unrouted_to_sink_flow == debug.num_unrouted);
assert(height(escape_points) == debug.num_routed);
end

function [names,rows] = append_summary(names,rows,name,route_lines,escape_points,debug)
names(end+1,1) = name;
rows(end+1,:) = {debug.active_pin_count,debug.num_routed, ...
    debug.num_unrouted,debug.routing_complete,height(route_lines), ...
    height(escape_points),nnz(debug.used_vacancy_component)};
end

function pad_present = set_missing(pad_present,cells)
pad_present(sub2ind(size(pad_present),cells(:,1),cells(:,2))) = false;
end

function assert_rejected(n,wire_width,orth_spacing,cells,message_fragment)
pad_present = set_missing(true(n,n),cells);
try
    Diag_Escape_Router_With_Unrouted( ...
        n,wire_width,orth_spacing,pad_present);
catch ME
    assert(contains(ME.message,message_fragment));
    return
end
error('Expected invalid missing-pad map to be rejected.');
end
