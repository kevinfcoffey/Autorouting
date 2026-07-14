function results = Test_Diag_Escape_Router()
% Regression cases for the callable missing-pad diagonal router.
n = 10;
wire_width = 4;
orth_spacing = 30;

cases = cell(6,1);
cases{1} = true(n,n);
cases{2} = set_missing(true(n,n),[5 5]);
cases{3} = set_missing(true(n,n),[3 3;7 7]);
cases{4} = set_missing(true(n,n),[5 5;5 6]);
cases{5} = set_missing(true(n,n),[5 5;6 5]);
cases{6} = set_missing(true(n,n),[5 5;5 6;6 5;6 6]);

results = table('Size',[numel(cases) 5], ...
    'VariableTypes',{'double','double','double','double','logical'}, ...
    'VariableNames',{'case_id','populated_pads','route_lines', ...
    'escape_points','fan_input_valid'});
for case_ix = 1:numel(cases)
    pad_present = cases{case_ix};
    [grid_points,route_lines,escape_points,debug] = ...
        Diag_Escape_Router(n,wire_width,orth_spacing,pad_present);
    assert(height(grid_points) == nnz(pad_present));
    assert(debug.active_pin_count == nnz(pad_present));
    assert(all(isfinite(route_lines{:,:}),'all'));
    assert(all(isfinite(escape_points{:,:}),'all'));
    assert(height(unique(escape_points,'rows')) == height(escape_points));
    results(case_ix,:) = {case_ix,nnz(pad_present),height(route_lines), ...
        height(escape_points),all(ismember({'x','y'}, ...
        escape_points.Properties.VariableNames))};
end

assert_rejected(n,wire_width,orth_spacing,[1 5], ...
    'Boundary missing pads are not supported');
assert_rejected(n,wire_width,orth_spacing,[5 5;5 6;6 5], ...
    'Only rectangles are supported');
end

function pad_present = set_missing(pad_present,cells)
pad_present(sub2ind(size(pad_present),cells(:,1),cells(:,2))) = false;
end

function assert_rejected(n,wire_width,orth_spacing,cells,message_fragment)
pad_present = set_missing(true(n,n),cells);
try
    Diag_Escape_Router(n,wire_width,orth_spacing,pad_present);
catch ME
    assert(contains(ME.message,message_fragment));
    return
end
error('Expected invalid missing-pad map to be rejected.');
end
