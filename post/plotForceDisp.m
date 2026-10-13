%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: October 19, 2025                                                       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% This function plots the force versus displacement and exports the figure in
% a scalable vector graphics (svg) format in the directory figures.
%
% Inputs:
% -------
% params (struct): Input and pre-processed parameters of the structure
% dofList (array): Indices of the DOFs whose force-disp curves are required
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function plotForceDisp(params, dofList)
% Unpack encapsulated input parameters
U        = params.U;
P        = params.P;
nFree    = params.nFree;
identity = params.identity;

% Default: plot all free dofs
if nargin < 2 || isempty(dofList)
    dofList = 1:nFree;
end

% Create figure
fig = figure('Name','Load-Displacement','NumberTitle','off'); hold on;
colors = lines(numel(dofList));
set(gcf, ...
    'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontName', 'Arial', ...
    'DefaultLegendFontName', 'Arial', ...
    'DefaultTextFontSize', 12, ...
    'DefaultAxesFontSize', 12);

for k = 1:numel(dofList)
    idx = dofList(k);      % free DOF index
    u = U(idx, :);     % displacement history
    f = P(idx, :);         % load history
    
    % Find node and DOF type from identity
    [node, dof] = find(identity == idx);
    if dof == 1
        dofLabel = 'X';
    elseif dof == 2
        dofLabel = 'Y';
    else
        dofLabel = sprintf('DOF%d', dof);
    end
    
    % Plot
    h = plot(u, f, 'LineWidth', 3, 'Color', colors(k,:), ...
         'DisplayName', sprintf('Node %d, %s', node, dofLabel));
    h.UserData.pointIdx = 1:numel(u);
    h.UserData.freeDof = idx;
    h.UserData.node = node;
    h.UserData.dof = dofLabel;

    h.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Point index', h.UserData.pointIdx);
    h.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Free DOF', repmat(idx, 1, numel(u)));
    h.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Node', repmat(node, 1, numel(u)));
    h.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('DOF', repmat({dofLabel}, 1, numel(u)));
end
legend('Location', 'best', 'EdgeColor', 'none', 'BackgroundAlpha', 0);
xlabel('Displacement (m)', 'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'normal');
ylabel('Load (N)', 'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'normal');
title('Load–Displacement Curves', 'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'normal');
y = yline(0, 'k', 'DisplayName', '');
x = xline(0, 'k', 'DisplayName', '');
y.Annotation.LegendInformation.IconDisplayStyle = 'off';
x.Annotation.LegendInformation.IconDisplayStyle = 'off';
grid on;

datacursormode(fig, 'on');
end
