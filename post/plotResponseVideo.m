%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: April 29, 2026                                                        %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% This function generates a video with structural deformation, force-
% displacement response, and energy history in one combined view.
%
% Inputs:
% -------
% params (struct): Input and solved response parameters of the structure.
% titleText (string): Video title suffix.
% dofList (array): Optional free DOF indices for force-displacement curves.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [] = plotResponseVideo(params, titleText, dofList)
if nargin < 2 || isempty(titleText)
    titleText = "";
end

% --- Unpack structural deformation data --- %
nodeLoc = params.nodeLoc;
links = params.links;
springs = params.springs;
restraint = params.restraint;
nodeForce = params.nodeForce;
force = params.force;
L0 = params.L0;
nNodes = params.nNodes;

% --- Unpack response histories --- %
U = params.U;
P = params.P;
nFree = params.nFree;
identity = params.identity;

if nargin < 3 || isempty(dofList)
    dofList = 1:nFree;
end

numSteps = min([params.numSteps, ...
    size(nodeLoc, 3) - 1, ...
    size(nodeForce, 3) - 1, ...
    size(U, 2) - 1, ...
    size(P, 2) - 1, ...
    size(params.alpha, 2) - 1, ...
    size(params.barIntForce, 2) - 1]);

frameStride = 60;
frameIdx = 1:frameStride:(numSteps + 1);
if frameIdx(end) ~= numSteps + 1
    frameIdx(end + 1) = numSteps + 1;
end

barThickness = 0.065 * mean(L0);

fprintf("PLOT: Combined structural response video\n");

% --- Pre-compute energy histories from plotEnergy.m logic --- %
[barEnergy, springEnergy, externalWork] = localEnergyHistories(params, numSteps);
internalWork = barEnergy + springEnergy;

% --- Video setup --- %
outDir = "videos";
if ~exist(outDir, 'dir'), mkdir(outDir); end
videoFile = fullfile(outDir, "ResponseVideo" + string(titleText) + ".mp4");
v = VideoWriter(videoFile, 'MPEG-4');
v.FrameRate = 30;
v.Quality = 100;
open(v);

% Each panel is rendered in a separate simple figure and then composited as
% pixels.  Capture is performed with print('-RGBImage'), rather than getframe:
% macOS can return stale pixels when getframe switches between OpenGL windows.
figStruct = localCreateFigure('Structural deformation panel', [30 100 650 760]);
figForce = localCreateFigure('Force-displacement panel', [710 500 650 360]);
figEnergy = localCreateFigure('Energy panel', [710 100 650 360]);

axStruct = axes('Parent', figStruct);
axForce = axes('Parent', figForce);
axEnergy = axes('Parent', figEnergy);

% --- Structural axis limits --- %
xHist = nodeLoc(:, 1, 1:numSteps+1);
yHist = nodeLoc(:, 2, 1:numSteps+1);
xMin = min(xHist(:)) - 1;
xMax = max(xHist(:)) + 1;
yMin = min(yHist(:)) - 1;
yMax = max(yHist(:)) + 1;
[xLimStruct, yLimStruct] = localEqualScaleLimits(axStruct, [xMin xMax], [yMin yMax]);

xlim(axStruct, xLimStruct);
ylim(axStruct, yLimStruct);
daspect(axStruct, [1 1 1]);
set(axStruct, ...
    'XLimMode', 'manual', ...
    'YLimMode', 'manual', ...
    'DataAspectRatioMode', 'manual');
axis(axStruct, 'off');

% --- Force-displacement curves --- %
axes(axForce);
hold(axForce, 'on');
colors = lines(numel(dofList));
fdLive = gobjects(numel(dofList), 1);

for k = 1:numel(dofList)
    idx = dofList(k);
    u = U(idx, 1:numSteps+1);
    f = P(idx, 1:numSteps+1);

    [node, dof] = find(identity == idx);
    if dof == 1
        dofLabel = 'X';
    elseif dof == 2
        dofLabel = 'Y';
    else
        dofLabel = sprintf('DOF%d', dof);
    end

    plot(axForce, u, f, 'LineWidth', 2.5, 'Color', colors(k, :), ...
        'DisplayName', sprintf('Node %d, %s', node, dofLabel));
    fdLive(k) = plot(axForce, u(1), f(1), 'o', ...
        'MarkerSize', 8, ...
        'MarkerFaceColor', colors(k, :), ...
        'MarkerEdgeColor', 'k', ...
        'HandleVisibility', 'off');
end

y = yline(axForce, 0, 'k', 'DisplayName', '');
x = xline(axForce, 0, 'k', 'DisplayName', '');
y.Annotation.LegendInformation.IconDisplayStyle = 'off';
x.Annotation.LegendInformation.IconDisplayStyle = 'off';
grid(axForce, 'on');
xlabel(axForce, 'Displacement (m)', 'FontSize', 14, 'FontWeight', 'normal');
ylabel(axForce, 'Load (N)', 'FontSize', 14, 'FontWeight', 'normal');
title(axForce, 'Load-Displacement Curves', 'FontSize', 14, 'FontWeight', 'normal');
legend(axForce, 'Location', 'best', 'EdgeColor', 'none');
axis(axForce, localAxisLimits(U(dofList, 1:numSteps+1), P(dofList, 1:numSteps+1)));

% --- Energy curves --- %
axes(axEnergy);
hold(axEnergy, 'on');
incVec = 0:numSteps;
energyArea = area(axEnergy, incVec, ...
    [barEnergy(1:numSteps+1)' springEnergy(1:numSteps+1)'], ...
    'LineStyle', 'none');
set(energyArea(1), 'FaceColor', [255, 166, 0] / 255);
set(energyArea(2), 'FaceColor', [255, 99, 97] / 255);
plot(axEnergy, incVec, externalWork(1:numSteps+1), ...
    'LineStyle', '--', 'LineWidth', 2.5, 'Color', [0, 63, 92] / 255, ...
    'DisplayName', 'External Work');
energyLive = plot(axEnergy, incVec(1), internalWork(1), 'o', ...
    'MarkerSize', 8, ...
    'MarkerFaceColor', [0, 63, 92] / 255, ...
    'MarkerEdgeColor', 'k', ...
    'HandleVisibility', 'off');

legend(axEnergy, {'Bar Energy', 'Spring Energy', 'External Work'}, ...
    'Location', 'northwest', 'EdgeColor', 'none');
grid(axEnergy, 'on');
xlabel(axEnergy, 'Load Increment', 'FontSize', 14, 'FontWeight', 'normal');
ylabel(axEnergy, 'Energy (Nm)', 'FontSize', 14, 'FontWeight', 'normal');
title(axEnergy, 'Energy Balance Analysis', 'FontSize', 14, 'FontWeight', 'normal');
axis(axEnergy, localAxisLimits(incVec, [barEnergy(1:numSteps+1); ...
    springEnergy(1:numSteps+1); externalWork(1:numSteps+1); internalWork(1:numSteps+1)]));

outRows = [];
outCols = [];

for incr = frameIdx
    % --- Update structural deformation --- %
    cla(axStruct);
    axes(axStruct);
    hold(axStruct, 'on');
    xlim(axStruct, xLimStruct);
    ylim(axStruct, yLimStruct);
    daspect(axStruct, [1 1 1]);
    axis(axStruct, 'off');
    title(axStruct, sprintf('Structural Deformation: Increment %d', incr - 1), ...
        'FontSize', 14, 'FontWeight', 'normal');

    for bar = 1:size(links, 1)
        p1 = nodeLoc(links(bar, 1), :, incr);
        p2 = nodeLoc(links(bar, 2), :, incr);
        drawBar(p1, p2, barThickness);
    end

    for n = 1:size(nodeLoc, 1)
        center = nodeLoc(n, :, incr);
        drawNode(center(1), center(2), 0.5 * barThickness);
    end

    for spr = 1:size(springs, 1)
        drawSpring(springs(spr, :), nodeLoc(:, :, incr), barThickness);
    end

    triSize = 1.2 * barThickness;
    for s = 1:size(restraint, 1)
        if any(restraint(s, :))
            cx = nodeLoc(s, 1, incr);
            cy = nodeLoc(s, 2, incr);
            if all(restraint(s, :))
                drawFixedSupport(cx, cy, triSize, s, links, nodeLoc(:, :, incr));
            elseif restraint(s, 2) && ~restraint(s, 1)
                drawRollerSupport(cx, cy, triSize, 'horizontal')
            elseif restraint(s, 1) && ~restraint(s, 2)
                drawRollerSupport(cx, cy, triSize, 'vertical')
            end
        end
    end

    for n = 1:nNodes
        if any(force(n, :)) && norm(nodeForce(n, :, incr)) > 0
            drawArrow(nodeLoc(n, :, incr), nodeForce(n, :, incr), barThickness);
        end
    end

    % --- Update live response markers --- %
    for k = 1:numel(dofList)
        idx = dofList(k);
        set(fdLive(k), 'XData', U(idx, incr), 'YData', P(idx, incr));
    end
    set(energyLive, 'XData', incr - 1, 'YData', internalWork(incr));

    % Complete all graphics work before the off-screen RGB render.  Unlike
    % drawnow limitrate, this prevents one panel's OpenGL framebuffer from
    % leaking into the next panel's captured image on macOS.
    drawnow;

    structFrame = localCaptureFrame(figStruct);
    forceFrame = localCaptureFrame(figForce);
    energyFrame = localCaptureFrame(figEnergy);
    rgb = localComposeFrame(structFrame, forceFrame, energyFrame);

    if isempty(outRows)
        outRows = size(rgb, 1) - mod(size(rgb, 1), 2);
        outCols = size(rgb, 2) - mod(size(rgb, 2), 2);
    end
    rgb = localFitFrame(rgb, outRows, outCols);
    writeVideo(v, rgb);
end

close(v);
close(figStruct);
close(figForce);
close(figEnergy);
fprintf("Saved: %s\n", videoFile);
end

function fig = localCreateFigure(name, pos)
fig = figure('Name', name, ...
    'NumberTitle', 'off', ...
    'Color', 'w', ...
    'Renderer', 'opengl', ...
    'Units', 'pixels', ...
    'Position', pos, ...
    'Visible', 'on');

set(fig, ...
    'DefaultTextFontName', 'Arial', ...
    'DefaultAxesFontName', 'Arial', ...
    'DefaultLegendFontName', 'Arial', ...
    'DefaultTextFontSize', 12, ...
    'DefaultAxesFontSize', 12);
end

function rgb = localCaptureFrame(fig)
try
    % Deterministic figure render.  getframe captures the visible OpenGL
    % framebuffer and is unreliable when several macOS OpenGL figures are
    % captured sequentially in one loop.
    rgb = print(fig, '-RGBImage');
catch
    fr = getframe(fig);
    rgb = fr.cdata;
end

if ndims(rgb) == 2, rgb = repmat(rgb, 1, 1, 3); end
if size(rgb, 3) == 4, rgb = rgb(:, :, 1:3); end
end

function rgb = localComposeFrame(structFrame, forceFrame, energyFrame)
leftRows = size(structFrame, 1);
leftCols = size(structFrame, 2);
rightRows = size(forceFrame, 1) + size(energyFrame, 1);
rightCols = max(size(forceFrame, 2), size(energyFrame, 2));

outRows = max(leftRows, rightRows);
outCols = leftCols + rightCols;
rgb = uint8(255 * ones(outRows, outCols, 3));

structTop = floor((outRows - leftRows) / 2) + 1;
rgb(structTop:structTop+leftRows-1, 1:leftCols, :) = structFrame;

rightStart = leftCols + 1;
rgb(1:size(forceFrame, 1), rightStart:rightStart+size(forceFrame, 2)-1, :) = forceFrame;
energyTop = outRows - size(energyFrame, 1) + 1;
rgb(energyTop:outRows, rightStart:rightStart+size(energyFrame, 2)-1, :) = energyFrame;
end

function rgb = localFitFrame(rgb, outRows, outCols)
fitFrame = uint8(255 * ones(outRows, outCols, 3));
nRows = min(outRows, size(rgb, 1));
nCols = min(outCols, size(rgb, 2));
fitFrame(1:nRows, 1:nCols, :) = rgb(1:nRows, 1:nCols, :);
rgb = fitFrame;
end

function [xLim, yLim] = localEqualScaleLimits(ax, xLimIn, yLimIn)
fig = ancestor(ax, 'figure');
figPos = get(fig, 'Position');
axPos = get(ax, 'Position');
axWidth = figPos(3) * axPos(3);
axHeight = figPos(4) * axPos(4);
targetAspect = axWidth / axHeight;

xCtr = mean(xLimIn);
yCtr = mean(yLimIn);
xRange = diff(xLimIn);
yRange = diff(yLimIn);

if xRange == 0
    xRange = 1;
end
if yRange == 0
    yRange = 1;
end

dataAspect = xRange / yRange;
if dataAspect > targetAspect
    yRange = xRange / targetAspect;
else
    xRange = yRange * targetAspect;
end

xLim = xCtr + 0.5 * xRange * [-1 1];
yLim = yCtr + 0.5 * yRange * [-1 1];
end

function [barEnergy, springEnergy, externalWork] = localEnergyHistories(params, numSteps)
kT = params.kT;
alpha = params.alpha;
alpha0 = params.alpha0;
P = params.P;
U = params.U;
barIntForce = params.barIntForce;
nHist = min(size(U, 2), size(P, 2));

externalWork = zeros(1, nHist);
for inc = 2:nHist
    UIncr = U(:, inc) - U(:, inc - 1);
    PAvg = (P(:, inc) + P(:, inc - 1)) / 2;
    externalWork(inc) = externalWork(inc - 1) + sum(UIncr .* PAvg);
end

springEnergy = zeros(1, nHist);
hasExactBarEnergy = isfield(params, 'barEnergy') && ...
                    numel(params.barEnergy) >= numSteps + 1;
if hasExactBarEnergy
    barEnergy = reshape(params.barEnergy(1:numSteps + 1), 1, []);
else
    barEnergy = zeros(1, nHist);
end

for inc = 2:(numSteps + 1)
    dU = U(:, inc) - U(:, inc - 1);

    % Spring strain energy
    % LINEAR SPRING
    % springEnergy(inc) = 0.5 * kT' * (alpha(:, inc) - alpha0).^2;

    
    % ENRICHED SPRING
    alpha1 = deg2rad(30); alpha2 = 2 * pi - alpha1; delta = deg2rad(25);
    % Us_i = enrichedSpringEnergy(kT, alpha(:, inc), alpha0, alpha1, alpha2, delta);

    % MAGNETIC HINGE
    nPeaks = 4; epsSmooth = 5;
    Us_i = magneticMultistableHingeEnergy(kT, alpha(:, inc), alpha0, ...
        alpha1, alpha2, delta, nPeaks, epsSmooth);

    springEnergy(inc) = sum(Us_i);

    if ~hasExactBarEnergy
        barAvgE = (barIntForce(:, inc) + barIntForce(:, inc - 1))';
        barEnergy(inc) = barEnergy(inc - 1) + 0.5 * barAvgE * dU;
    end
end
end

function lim = localAxisLimits(xData, yData)
xMin = min(xData(:));
xMax = max(xData(:));
yMin = min(yData(:));
yMax = max(yData(:));

if xMin == xMax
    xPad = max(1, abs(xMin) * 0.1);
else
    xPad = 0.06 * (xMax - xMin);
end

if yMin == yMax
    yPad = max(1, abs(yMin) * 0.1);
else
    yPad = 0.06 * (yMax - yMin);
end

lim = [xMin - xPad, xMax + xPad, yMin - yPad, yMax + yPad];
end
