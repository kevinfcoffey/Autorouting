%% Orthogonal BGA routing with explicit unrouted-pad reporting
clc; clear; close all;

router_root = fileparts(mfilename('fullpath'));
addpath(router_root);

n = 10;
pad_diameter = 2;
pad_pitch = 10;
wire_width = 1;
wire_spacing = 1;
pad_present = true(n,n);
pad_present(5:6,5:6) = false;

% Test-only override makes partial routing visible. Omit the options input
% for normal production routing.
options = struct('test_force_unrouted_pin_ids',[11 12]);
[grid_points,route_lines,escape_points,debug] = ...
    Ortho_Escape_Router_With_Unrouted(n,pad_diameter,pad_pitch, ...
    wire_width,wire_spacing,pad_present,1,options);

figure('Name','Orthogonal routing with unrouted pads','NumberTitle','off');
hold on; axis equal;
plot(grid_points.x,grid_points.y,'o','DisplayName','Populated pad');
for line_ix = 1:height(route_lines)
    plot([route_lines.x1(line_ix) route_lines.x2(line_ix)], ...
        [route_lines.y1(line_ix) route_lines.y2(line_ix)], ...
        'g-','LineWidth',1.25,'HandleVisibility','off');
end
if ~isempty(escape_points)
    plot(escape_points.x,escape_points.y,'g.', ...
        'MarkerSize',12,'DisplayName','Physical escape point');
end

missing_ids = find(~reshape(pad_present.',[],1));
if ~isempty(missing_ids)
    [missing_x,missing_y] = pad_id_coordinates(missing_ids,n,pad_pitch);
    plot(missing_x,missing_y,'ks','MarkerSize',9,'LineWidth',1.5, ...
        'DisplayName','Missing pad');
end
if debug.num_unrouted > 0
    [unrouted_x,unrouted_y] = pad_id_coordinates( ...
        debug.unrouted_pin_ids,n,pad_pitch);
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

function [x,y] = pad_id_coordinates(ids,n,pad_pitch)
rows = ceil(ids/n);
cols = mod(ids-1,n)+1;
x = (cols-1)*pad_pitch;
y = (n-rows)*pad_pitch;
end
