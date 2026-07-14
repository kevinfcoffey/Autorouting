%% Missing-pad diagonal escape routing and fan-in example
clc; clear; close all;

repo_root = fileparts(fileparts(mfilename('fullpath')));
addpath(repo_root);
addpath(fileparts(mfilename('fullpath')));

n = 10;
wire_width = 4;
orth_spacing = 30;
pad_present = true(n,n);
pad_present(5:6,5:6) = false;

[grid_points,route_lines,escape_points,debug] = ...
    Diag_Escape_Router(n,wire_width,orth_spacing,pad_present);

fan_side = 'top';
fan_offset = 500;
[fanin_lines,fanin_debug] = Fan_In_Escape_Endpoints_General( ...
    escape_points,wire_width,fan_side,fan_offset);
all_route_lines = [route_lines;fanin_lines(:,1:4)];

figure('Name','Missing-pad escape routing with fan-in','NumberTitle','off');
hold on; axis equal;
plot(grid_points.x,grid_points.y,'o');
for k = 1:height(all_route_lines)
    plot([all_route_lines.x1(k) all_route_lines.x2(k)], ...
        [all_route_lines.y1(k) all_route_lines.y2(k)],'g-', ...
        'LineWidth',1.25);
end
xlabel('um'); ylabel('um');
title(sprintf('%d populated pads, %d vacancy components', ...
    debug.active_pin_count,numel(debug.vacancy_components)));
hold off; drawnow;

if ~fanin_debug.status.success
    warning('Fan-in stopped: %s',fanin_debug.status.reason);
end
