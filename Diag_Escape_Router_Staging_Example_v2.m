%% 1A. Define Routing Inputs
clc; clear; close all; 
n = 20;
wire_width = 5;
orth_spacing = 50;

%% 1B. Run Callable Escape Router v2
[grid_points, route_lines, escape_points] = Diag_Escape_Router_Function_v2(n, wire_width, orth_spacing);

%% 1C. Run Fan-In Router
fan_side = 'top';      % 'top', 'right', 'bottom', or 'left'
fan_offset = 500;      % um from escaped-endpoint bounding box
[fanin_lines,debug] = Fan_In_Escape_Endpoints_General(escape_points, wire_width, fan_side, fan_offset);

%% 1D. Combine Geometry
all_route_lines = [route_lines; fanin_lines(:,1:4)];

%% 1E. Plot Returned Physical Geometry
figure('Name', 'Escape-routed grid with fan-in geometry', 'NumberTitle', 'off');
hold on;
axis equal;

plot(grid_points.x, grid_points.y, 'o');

for k = 1:height(all_route_lines)
    plot([all_route_lines.x1(k), all_route_lines.x2(k)], ...
         [all_route_lines.y1(k), all_route_lines.y2(k)], ...
         'g-', ...
         'LineWidth', 1.25);
end

xlabel('um');
ylabel('um');
title('Escape-routed grid with fan-in geometry');
hold off;
drawnow;
