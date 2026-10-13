%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: June 08, 2026                                                          %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% This function plots the work done by external forces and compares it to the
% strain energies of the bar and spring members with respect to displacement at
% a specified free DOF.
%
% Inputs:
% -------
% params (struct): input and pre-processed parameters of the structure.
% dof (int): free DOF index whose displacement history is used for the x-axis.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [] = plotEnergyDisp(params, dof)
% Unpack encapsulated input parameters
kT = params.kT;
alpha = params.alpha;
alpha0 = params.alpha0;
P = params.P;
U = params.U;
nFree = params.nFree;
numSteps = min(params.numSteps, size(P, 2)-1);
barIntForce = params.barIntForce;

if nargin < 2 || isempty(dof)
    if isfield(params, 'idxCtrlU') && ~isempty(params.idxCtrlU)
        dof = params.idxCtrlU;
    else
        dof = 1;
    end
end

if ~isscalar(dof) || dof ~= round(dof) || dof < 1 || dof > nFree
    error('plotEnergyVDisp:InvalidDof', ...
          'dof must be a scalar free DOF index between 1 and %d.', nFree);
end

displacement = U(dof, 1:numSteps+1);

% Calculate external work
externalWork = zeros(1, size(U, 2));
for inc = 2:size(U, 2)
    UIncr = U(:, inc) - U(:, inc-1);
    PAvg = (P(:, inc) + P(:, inc-1)) / 2;
    externalWork(inc) = externalWork(inc-1) + sum(UIncr .* PAvg);
end

% Calculate internal work
springEnergy = zeros(1, size(U, 2));
barEnergy = zeros(1, size(U, 2));

for inc = 2:(numSteps + 1)
    dU = U(:, inc) - U(:, inc - 1);
    
    % Spring strain energy
    % LINEAR SPRING
    % springEnergy(1, inc) = 0.5 * kT' * (alpha(:, inc) - alpha0).^2;
    
    alpha1 = deg2rad(30); alpha2 = 2 * pi - alpha1; delta = deg2rad(15);

    % ENRICHED SPRING
    % Us_i = enrichedSpringEnergy(kT, alpha(:,inc), alpha0, alpha1, alpha2, delta);
            
    % MAGNETIC HINGE
    nPeaks = 2; epsSmooth = 1;
    Us_i = magneticMultistableHingeEnergy(kT, alpha(:, inc), alpha0, ...
                                          alpha1, alpha2, delta, ...
                                          nPeaks, epsSmooth);

    springEnergy(1, inc) = sum(Us_i);

    % Bar strain energy
    barAvgE = (barIntForce(:, inc) + barIntForce(:, inc - 1))';
    barEnergy(1, inc) = barEnergy(1, inc - 1) + 0.5 * barAvgE * dU;
end

% Total internal work
internalWork = barEnergy + springEnergy;

% --- Plot
figure('Name', 'Energy Analysis vs Displacement', 'NumberTitle', 'off');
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
area(displacement, [barEnergy(1:numSteps+1)' springEnergy(1:numSteps+1)'], ...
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

annotation('textbox', [textBoxX, textBoxY, textBoxWidth, textBoxHeight], ...
           'String', textStr, 'FitBoxToText', 'on', ...
           'BackgroundColor', 'white', 'EdgeColor', 'none', ...
           'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
           'FaceAlpha', 0);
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
