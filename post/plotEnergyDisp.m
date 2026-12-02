%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: June 08, 2026                                                          %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% This function plots the work done by external forces and compares it to the
% strain energies of the bar and spring members with respect to displacement at
% a specified free DOF or the mean of several free DOFs.
%
% Inputs:
% -------
% params (struct): input and pre-processed parameters of the structure.
% dof (array): Free DOF indices used to calculate the x-axis displacement.
% referenceInitialEnergy (logical): Plot strain-energy changes if true.
%
% Outputs:
% --------
% fig (handle): Energy-displacement figure.
% energy (struct): Absolute strain energies, displayed stored energy and work.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [fig, energy] = plotEnergyDisp(params, dof, referenceInitialEnergy)
U = params.U;
nFree = params.nFree;
numSteps = min(params.numSteps, size(params.P, 2)-1);

if nargin < 3
    referenceInitialEnergy = isfield(params, 'referenceInitialEnergy') && ...
        params.referenceInitialEnergy;
end

if nargin < 2 || isempty(dof)
    if isfield(params, 'idxCtrlU') && ~isempty(params.idxCtrlU)
        dof = params.idxCtrlU;
    else
        dof = 1;
    end
end

if ~isvector(dof) || any(dof ~= round(dof) | dof < 1 | dof > nFree)
    error('plotEnergyVDisp:InvalidDof', ...
          'dof must contain free DOF indices between 1 and %d.', nFree);
end

displacement = mean(U(dof, 1:numSteps+1), 1);

[barEnergy, springEnergyHist, externalWork, energy] = ...
    responseEnergyHistories(params, numSteps, referenceInitialEnergy);
internalWork = barEnergy + springEnergyHist;
energy.internalWork = internalWork;
energy.externalWork = externalWork;

% --- Plot
fig = figure('Name', 'Energy Analysis vs Displacement', 'NumberTitle', 'off');
hold on;

% Global text/axes defaults for this figure
set(gcf, ...
    'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontName', 'Arial', ...
    'DefaultLegendFontName', 'Arial', ...
    'DefaultTextFontSize', 14, ...
    'DefaultAxesFontSize', 14);

% Stacked area for bar + spring energies
colors = ["#ffa600", "#ff6361", "#bc5090"]; colororder(colors);
area(displacement, [barEnergy(1:numSteps+1)' ...
                    springEnergyHist(1:numSteps+1)'], ...
     'LineStyle', 'none');
plot(displacement, externalWork(1:numSteps+1), ...
     'LineStyle', '--', 'LineWidth', 3, 'Color', '#003f5c', ...
     'DisplayName', 'External Work');
energyDiff = abs(externalWork(1:numSteps+1) - internalWork(1:numSteps+1));

% Fix legend in the northwest corner, left aligned
leg = legend({'Bar Energy','Spring Energy','External Work'}, ...
             'Location', 'northwest', 'EdgeColor', 'none', ...
             'BackgroundAlpha', 0);
set(leg, 'Units', 'normalized');
legPos = get(leg, 'Position');

% Calculate energy conservation info
maxEnergyDiff = max(energyDiff);
maxEnergy = max(max(internalWork(1:numSteps+1)), max(externalWork(1:numSteps+1)));
if maxEnergy > 0
    relativeError = maxEnergyDiff / maxEnergy * 100;
else
    relativeError = 0;
    warning('Maximum energy is zero - cannot calculate relative error');
end

% Place textbox directly below legend, left aligned
textStr = sprintf('Max Relative Error: %.3f%%', relativeError);
textBoxWidth = legPos(3); % same width as legend
textBoxHeight = 0.08;     % tweak if needed
textBoxX = legPos(1);     % align left edge
textBoxY = legPos(2) - textBoxHeight - 0.5*textBoxHeight; % below legend

% annotation('textbox', [textBoxX, textBoxY, textBoxWidth, textBoxHeight], ...
%            'String', textStr, 'FitBoxToText', 'on', ...
%            'BackgroundColor', 'white', 'EdgeColor', 'none', ...
%            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
%            'FaceAlpha', 0);
grid on;
xlabel(getDisplacementLabel(params, dof), ...
       'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'normal');
ylabel('Energy (Nm)', 'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'normal');
title('Energy Balance Analysis', 'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'normal');
y = yline(0, 'k', 'DisplayName', '');
x = xline(0, 'k', 'DisplayName', '');
y.Annotation.LegendInformation.IconDisplayStyle = 'off';
x.Annotation.LegendInformation.IconDisplayStyle = 'off';
end

function label = getDisplacementLabel(params, dof)
if numel(dof) > 1
    label = 'Mean displacement (m)';
    return
end
label = sprintf('Displacement at Free DOF %d (m)', dof);

if ~isfield(params, 'identity') || isempty(params.identity)
    return;
end

[node, dofType] = find(params.identity == dof);
if isempty(node)
    return;
end

if dofType == 1
    dofLabel = 'X';
elseif dofType == 2
    dofLabel = 'Y';
else
    dofLabel = sprintf('DOF%d', dofType);
end

label = sprintf('Displacement at Node %d, %s (m)', node, dofLabel);
end
