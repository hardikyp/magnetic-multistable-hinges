%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: October 19, 2025                                                       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% Plot force versus displacement for individual DOFs or their mean.
%
% Inputs:
% -------
% params (struct): Input and pre-processed parameters of the structure
% dofList (array): Indices of the DOFs whose force-disp curves are required
% useMean (logical): Plot the mean displacement and force if true.
%
% Outputs:
% --------
% fig (matlab.ui.Figure): Handle to the load-displacement figure.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function fig = plotForceDisp(params, dofList, useMean)
% Unpack encapsulated input parameters
U        = params.U;
P        = params.P;
nFree    = params.nFree;
identity = params.identity;

% Default: plot all free dofs
if nargin < 2 || isempty(dofList)
    dofList = 1:nFree;
end
if nargin < 3
    useMean = false;
end

% Create figure
fig = figure('Name','Load-Displacement','NumberTitle','off'); hold on;
set(gcf, ...
    'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontName', 'Arial', ...
    'DefaultLegendFontName', 'Arial', ...
    'DefaultTextFontSize', 12, ...
    'DefaultAxesFontSize', 12);

if useMean
    u = mean(U(dofList, :), 1);
    f = mean(P(dofList, :), 1);
    h = plot(u, f, 'LineWidth', 3, 'DisplayName', ...
        'Mean of selected DOFs');
    h.UserData.pointIdx = 1:numel(u);
    h.UserData.freeDofs = dofList;
    h.DataTipTemplate.DataTipRows(end+1) = ...
        dataTipTextRow('Point index', h.UserData.pointIdx);
    selectedDofs = mat2str(dofList(:).');
    h.DataTipTemplate.DataTipRows(end+1) = ...
        dataTipTextRow('Free DOFs', repmat({selectedDofs}, 1, numel(u)));
    xLabel = 'Mean displacement (m)';
    yLabel = 'Mean load (N)';
else
    colors = lines(numel(dofList));
    for k = 1:numel(dofList)
        idx = dofList(k);
        u = U(idx, :);
        f = P(idx, :);

        % Find node and DOF type from identity
        [node, dof] = find(identity == idx);
        if dof == 1
            dofLabel = 'X';
        elseif dof == 2
            dofLabel = 'Y';
        else
            dofLabel = sprintf('DOF%d', dof);
        end

        h = plot(u, f, 'LineWidth', 3, 'Color', colors(k,:), ...
            'DisplayName', sprintf('Node %d, %s', node, dofLabel));
        h.UserData.pointIdx = 1:numel(u);
        h.UserData.freeDof = idx;
        h.UserData.node = node;
        h.UserData.dof = dofLabel;

        h.DataTipTemplate.DataTipRows(end+1) = ...
            dataTipTextRow('Point index', h.UserData.pointIdx);
        h.DataTipTemplate.DataTipRows(end+1) = ...
            dataTipTextRow('Free DOF', repmat(idx, 1, numel(u)));
        h.DataTipTemplate.DataTipRows(end+1) = ...
            dataTipTextRow('Node', repmat(node, 1, numel(u)));
        h.DataTipTemplate.DataTipRows(end+1) = ...
            dataTipTextRow('DOF', repmat({dofLabel}, 1, numel(u)));
    end
    xLabel = 'Displacement (m)';
    yLabel = 'Load (N)';
end
legend('Location', 'best', 'EdgeColor', 'none', 'BackgroundAlpha', 0);
xlabel(xLabel, 'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'normal');
ylabel(yLabel, 'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'normal');
title('Load–Displacement Curves', 'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'normal');
y = yline(0, 'k', 'DisplayName', '');
x = xline(0, 'k', 'DisplayName', '');
y.Annotation.LegendInformation.IconDisplayStyle = 'off';
x.Annotation.LegendInformation.IconDisplayStyle = 'off';
grid on;

datacursormode(fig, 'on');
end
