%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: November 30, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Fold the upper and then the lower square with an exchanged diagonal brace.
% The unchanged ALCM traces each phase from a zero-moment configuration.
%
% Inputs:
% -------
% params (struct): Stacked-square geometry, material and load parameters.
% maxIncr (int): Maximum number of ALCM increments in each phase.
% arcLength (double): ALCM arc length.
%
% Outputs:
% --------
% results (struct): Combined ALCM histories, bar energy and brace per phase.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function results = solverStackedSquaresStaged(params, maxIncr, arcLength)
if nargin < 2 || isempty(maxIncr), maxIncr = 5000; end
if nargin < 3 || isempty(arcLength), arcLength = 0.0006; end

c = params.springParams;
rest = params.alpha0;
if c.useAlphaRest
    rest = c.alphaRest;
end
dir = sign(params.alpha0 - pi);
boundary = c.alpha1 + (dir > 0) * (c.alpha2 - c.alpha1);
turns = floor((dir .* (boundary - rest) + deg2rad(0.1)) / c.period);
center = rest + dir .* turns * c.period;
open = zeros(2, 1);
closed = zeros(2, 1);
for i = 1:2
    moment = @(a) hingeMoment(params, i, a);
    bracket = dir(i) * deg2rad([0.001, 0.1]);
    open(i) = fzero(moment, sort(rest(i) + bracket));
    closed(i) = fzero(moment, sort(center(i) - bracket));
end

startAngles = [open, [open(1); closed(2)]];
braceLinks = params.springs(:, [1, 3]);
firstPose = squarePose(params, open);
results = params;
results.PRef = loadVector(params.force, params.reshapeIdx);
results.braceLinks = braceLinks;
results.referenceInitialEnergy = true;
results.stage = [];
results.barEnergy = [];
results.nodeLoc = zeros(params.nNodes, params.nDof, 0);
results.nodeForce = zeros(params.nNodes, params.nDof, 0);
histories = {'P', 'U', 'alpha', 'barIntForce', 'sprIntForce', 'intForce', ...
             'axialF'};
for i = 1:numel(histories)
    results.(histories{i}) = [];
end

for stage = 1:2
    q = params;
    q.coords = squarePose(params, startAngles(:, stage));
    q.alpha0 = springInfo(q.coords, q.springs);
    q.springParams.useAlphaRest = true;
    q.springParams.alphaRest = rest;
    q.links = [params.links; braceLinks(stage, :)];
    q.A = [params.A; params.A(1)];
    q.E = [params.E; params.E(1)];
    q.nBars = params.nBars + 1;
    [q.L, q.theta] = barInfo(q.coords, q.links);
    q.L0 = [params.L0; q.L(end)];
    q.theta0 = q.theta;
    [q.mapBars, q.mapSprings] = ...
        generateMapping(q.identity, q.links, q.springs);
    r = solverALCM(q, maxIncr, arcLength);

    active = 3-stage;
    crossing = dir(active) * (r.alpha(active, :) - closed(active));
    stop = find(crossing >= 0, 1);
    if isempty(stop)
        error('Stage %d did not reach its folded well in %d increments.', ...
            stage, maxIncr)
    end
    keep = 1:stop-1;
    offset = loadVector(q.coords - firstPose, q.reshapeIdx);
    r.U = r.U + offset;
    r.axialF = r.axialF(1:params.nBars, :);
    for i = 1:numel(histories)
        name = histories{i};
        results.(name) = [results.(name), r.(name)(:, keep)];
    end

    x = r.nodeLoc(:, :, keep);
    results.nodeLoc = cat(3, results.nodeLoc, x);
    results.nodeForce = cat(3, results.nodeForce, r.nodeForce(:, :, keep));
    chord = x(q.links(:, 2), :, :) - x(q.links(:, 1), :, :);
    L = reshape(vecnorm(chord, 2, 2), q.nBars, []);
    energy = sum((q.E .* q.A ./ q.L0) .* (L - q.L0).^2, 1) / 2;
    results.barEnergy = [results.barEnergy, energy];
    results.stage = [results.stage, repmat(stage, 1, numel(keep))];
end
results.numSteps = size(results.U, 2) - 1;
results.coords = results.nodeLoc(:, :, end);
[results.L, results.theta] = barInfo(results.coords, results.links);
results.status = "OK";
end

function m = hingeMoment(p, i, angle)
c = p.springParams;
[~, m] = magneticMultistableHinge(p.kT(i), angle, p.alpha0(i), ...
    c.alpha1, c.alpha2, c.delta, c.period, c.epsSmooth, ...
    c.useAlphaRest, c.alphaRest(i));
end

function x = squarePose(p, angle)
% Preserve the story widths, sides and diagonal arm lengths. The upper
% diagonal can run in either direction, depending on the structure loader.
x = p.coords;
for i = 1:2
    n = p.springs(i, :);
    a = norm(p.coords(n(1), :) - p.coords(n(2), :));
    b = norm(p.coords(n(3), :) - p.coords(n(2), :));
    w = norm(p.coords(i+5, :) - p.coords(i, :));
    s = norm(p.coords(i+1, :) - p.coords(i, :));
    diagonal = 2*any(n([1, 3]) == i) - 1;
    diagSq = a^2 + b^2 - 2*a*b*cos(angle(i));
    dx = diagonal * (diagSq - w^2 - s^2) / (2*w);
    x(i+1, :) = x(i, :) + [dx, sqrt(s^2 - dx^2)];
    x(i+6, :) = x(i+1, :) + [w, 0];
    chord = x(n(3), :) - x(n(1), :);
    along = (a^2 - b^2 + diagSq) / (2*sqrt(diagSq));
    normal = -sign(sin(angle(i))) * [-chord(2), chord(1)];
    x(n(2), :) = x(n(1), :) + ...
        (along*chord + sqrt(a^2 - along^2)*normal) / sqrt(diagSq);
end
end
