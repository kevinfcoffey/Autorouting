%% Diagonal escape routing with explicit unrouted-pad fallback
clc; clear; close all;

repo_root = fileparts(fileparts(mfilename('fullpath')));
router_root = fileparts(mfilename('fullpath'));
addpath(repo_root);
addpath(router_root);

n = 10;
wire_width = 4;
orth_spacing = 30;
pad_present = true(n,n);
pad_present(5:6,5:6) = false;

% This deterministic test-only override makes the example visibly exercise
% partial routing. Omit the sixth argument in production.
options = struct('test_force_unrouted_pin_ids',[11 12]);
[grid_points,route_lines,escape_points,debug] = ...
    Diag_Escape_Router_With_Unrouted( ...
    n,wire_width,orth_spacing,pad_present,1,options);

% Only successful physical escape endpoints are offered to fan-in.
fanin_lines = table('Size',[0 4], ...
    'VariableTypes',repmat({'double'},1,4), ...
    'VariableNames',{'x1','y1','x2','y2'});
if height(escape_points) >= 3
    fan_side = 'top';
    fan_offset = 500;
    [fanin_result,fanin_debug] = Fan_In_Escape_Endpoints_General( ...
        escape_points,wire_width,fan_side,fan_offset);
    if fanin_debug.status.success
        fanin_lines = fanin_result(:,1:4);
    else
        warning('Fan-in stopped: %s',fanin_debug.status.reason);
    end
end
all_route_lines = [route_lines;fanin_lines];

figure('Name','Diagonal routing with unrouted pads','NumberTitle','off');
hold on; axis equal;
plot(grid_points.x,grid_points.y,'o','DisplayName','Populated pad');
for line_ix = 1:height(all_route_lines)
    plot([all_route_lines.x1(line_ix) all_route_lines.x2(line_ix)], ...
        [all_route_lines.y1(line_ix) all_route_lines.y2(line_ix)], ...
        'g-','LineWidth',1.25,'HandleVisibility','off');
end

if debug.num_unrouted > 0
    pad_pitch = wire_width+orth_spacing;
    unrouted_rows = ceil(debug.unrouted_pin_ids/n);
    unrouted_cols = mod(debug.unrouted_pin_ids-1,n)+1;
    unrouted_x = (unrouted_cols-1)*pad_pitch;
    unrouted_y = (n-unrouted_rows)*pad_pitch;
    plot(unrouted_x,unrouted_y,'rx','MarkerSize',12,'LineWidth',2, ...
        'DisplayName','Unrouted populated pad');
end

xlabel('um'); ylabel('um');
title(sprintf('%d routed / %d active; %d unrouted', ...
    debug.num_routed,debug.active_pin_count,debug.num_unrouted));
legend('Location','best');
hold off; drawnow;

fprintf('Unrouted pad IDs:');
fprintf(' %d',debug.unrouted_pin_ids);
fprintf('\n');
