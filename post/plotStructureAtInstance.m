%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: May 20, 2026                                                           %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% This function plots the deformed structure at a specified solution step.
% No figure or video file is saved.
%
% Inputs:
% -------
% params (struct): Solver output containing nodeLoc and nodeForce histories.
% title (string): Figure title string.
% stepIdx (int): Index of the solution step to plot.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [] = plotStructureAtInstance(params, plotTitle, stepIdx)
if nargin < 2 || strlength(string(plotTitle)) == 0
    plotTitle = "Deformed structure";
else
    plotTitle = string(plotTitle);
end

if nargin < 3
    error('plotStructureAtInstance requires params, title, and step index.');
end

nodeLoc = params.nodeLoc;
links = params.links;
springs = params.springs;
restraint = params.restraint;
force = params.force;
nNodes = params.nNodes;

nSteps = size(nodeLoc, 3);
if ~isscalar(stepIdx) || stepIdx ~= floor(stepIdx) || stepIdx < 1 || stepIdx > nSteps
    error('Step index must be an integer between 1 and %d.', nSteps);
end

coords = nodeLoc(:, :, stepIdx);

if isfield(params, 'L0') && ~isempty(params.L0)
    charLength = mean(params.L0);
else
    [L0, ~] = barInfo(coords, links);
    charLength = mean(L0);
end

xVals = reshape(nodeLoc(:, 1, :), [], 1);
yVals = reshape(nodeLoc(:, 2, :), [], 1);
span = max([max(xVals) - min(xVals), max(yVals) - min(yVals)]);
if ~isfinite(charLength) || charLength <= 0
    charLength = max(span, 1);
end

barThickness = 0.065 * charLength;
triSize = 1.2 * barThickness;
plotPad = max(4 * barThickness, 0.15 * max(charLength, span));

fprintf("PLOT: Deformed structure at step %d\n", stepIdx);

fig = figure('Name', char(plotTitle), 'NumberTitle', 'off', 'Color', 'w');
ax = axes('Parent', fig);
axes(ax);
hold(ax, 'on');
axis(ax, 'equal');
axis(ax, 'off');

xlim(ax, [min(xVals) - plotPad, max(xVals) + plotPad]);
ylim(ax, [min(yVals) - plotPad, max(yVals) + plotPad]);

% -- Plot bars -- %
for bar = 1:size(links, 1)
    p1 = coords(links(bar, 1), :);
    p2 = coords(links(bar, 2), :);
    drawBar(p1, p2, barThickness);
end

% -- Plot nodes -- %
for n = 1:size(coords, 1)
    center = coords(n, :);
    drawNode(center(1), center(2), 0.5 * barThickness);
end

% -- Plot springs -- %
for spr = 1:size(springs, 1)
    drawSpring(springs(spr, :), coords, barThickness);
end

% -- Plot supports -- %
for s = 1:size(restraint, 1)
    if any(restraint(s, :))
        cx = coords(s, 1);
        cy = coords(s, 2);

        if all(restraint(s, :))
            drawFixedSupport(cx, cy, triSize, s, links, coords);
        elseif restraint(s, 2) && ~restraint(s, 1)
            drawRollerSupport(cx, cy, triSize, 'horizontal');
        elseif restraint(s, 1) && ~restraint(s, 2)
            drawRollerSupport(cx, cy, triSize, 'vertical');
        end
    end
end

% -- Plot forces -- %
if isfield(params, 'nodeForce') && size(params.nodeForce, 3) >= stepIdx
    nodeForce = params.nodeForce;
    for n = 1:nNodes
        if any(force(n, :)) && norm(nodeForce(n, :, stepIdx)) > 0
            drawArrow(coords(n, :), nodeForce(n, :, stepIdx), barThickness);
        end
    end
end

title(ax, sprintf('%s - step %d', char(plotTitle), stepIdx), ...
    'FontName', 'Arial', 'FontWeight', 'normal');
drawnow;
end
