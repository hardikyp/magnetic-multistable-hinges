%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: December 01, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Fold rigid-bar rows from top to bottom with force-matched lock transfers.
%
% Inputs:
% -------
% params (struct): Model from loadStackedSquares or loadSquareGrid4x4.
% compression (double): Transfer compression per roof node in N. Default 75.
%
% Outputs:
% --------
% results (struct): Nodal response and ideal constraint force histories.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function results = solverStackedSquaresPreloaded(params, compression)
if nargin < 2
    compression = 75;
end

c = params.springParams;
rest = params.alpha0;
if c.useAlphaRest
    rest = c.alphaRest;
end
corners = [1, 6; 2, 7; 3, 8];
if isfield(params, 'cornerNodes')
    corners = params.cornerNodes;
end
nRows = size(corners, 1) - 1;
nRoof = size(corners, 2);
storySprings = reshape(1:params.nSpr, nRoof-1, nRows)';
dimensions = zeros(nRows, 4);
open = zeros(nRows, 1);
finish = zeros(nRows, 1);
finish(1) = 2*pi - c.delta - deg2rad(1);
if compression == 0
    transferBracket = c.alpha2 - deg2rad([0.1, 0.001]);
else
    transferBracket = [c.alpha2, 2*pi - c.delta - deg2rad(0.1)];
end

x = params.coords;
for i = 1:nRows
    hinges = storySprings(i, :);
    n = params.springs(hinges(1), :);
    left = corners(i, 1);
    right = corners(i, 2);
    above = corners(i+1, 1);
    dimensions(i, :) = [norm(x(n(1), :) - x(n(2), :)), ...
        norm(x(n(3), :) - x(n(2), :)), norm(x(right, :) - x(left, :)), ...
        norm(x(above, :) - x(left, :))];
    fy = @(a) storyForce(params, dimensions(i, :), hinges, a);
    bracket = rest(hinges(1)) + deg2rad([0.001, 0.1]);
    open(i) = fzero(fy, bracket);
    transferForce = @(a) fy(a) + compression;
    if i < nRows && compression ~= 0
        % Find the preloaded pose on the first compressive branch.
        peak = fminbnd(transferForce, open(i), open(i) + c.period/3);
        open(i) = fzero(transferForce, [open(i), peak]);
    end
    if i > 1
        finish(i) = fzero(transferForce, transferBracket);
    end
end

samples = 2001;
n = nRows * samples;
results = params;
results.alpha = zeros(params.nSpr, n);
results.stage = repelem(1:nRows, samples);
% One diagonal brace is enough to lock all the cells in a row.
results.braceLinks = params.springs(storySprings(:, 1), [1, 3]);
results.referenceInitialEnergy = true;
results.PRef = loadVector(params.force, params.reshapeIdx);
results.numSteps = n - 1;
results.barEnergy = zeros(1, n);
results.nodeLoc = zeros(params.nNodes, params.nDof, n);
results.nodeForce = zeros(params.nNodes, params.nDof, n);
results.U = zeros(numel(params.identity), n);
results.P = zeros(size(results.U));
results.barIntForce = zeros(size(results.U));
results.sprIntForce = zeros(size(results.U));
results.axialF = zeros(params.nBars, n);
% Store the active brace forces in bottom-to-top order at each sample.
results.braceAxialF = zeros(nRows-1, n);
roofDofs = params.identity(corners(end, :), 2);
start = squarePose(params, corners, storySprings, dimensions, open);

angles = open;
for stage = 1:nRows
    moving = nRows + 1 - stage;
    hinges = storySprings(moving, :);
    steps = (stage-1)*samples + (1:samples);
    rowAngles = repmat(angles, 1, samples);
    rowAngles(moving, :) = linspace(open(moving), finish(moving), samples);
    results.alpha(:, steps) = repelem(rowAngles, nRoof-1, 1);
    fy = storyForce(params, dimensions(moving, :), hinges, ...
        rowAngles(moving, :));
    results.P(roofDofs, steps) = repmat(fy, nRoof, 1);

    braced = (1:nRows) ~= moving;
    links = [params.links; results.braceLinks(braced, :)];
    map = generateMapping(params.identity, links, params.springs);
    for j = 1:samples
        k = steps(j);
        x = squarePose(params, corners, storySprings, dimensions, ...
            rowAngles(:, j));
        [axial, bar, spring] = constraintForces(params, x, links, map, ...
            results.P(:, k));
        results.nodeLoc(:, :, k) = x;
        results.U(:, k) = loadVector(x - start, params.reshapeIdx);
        results.axialF(:, k) = axial(1:params.nBars);
        results.braceAxialF(:, k) = axial(params.nBars+1:end);
        results.barIntForce(:, k) = bar;
        results.sprIntForce(:, k) = spring;
        fixed = params.nFree+1:numel(params.identity);
        results.P(fixed, k) = bar(fixed) + spring(fixed);
        results.nodeForce(:, :, k) = reshape( ...
            results.P(params.reshapeIdx, k), params.nDof, params.nNodes)';
    end
    angles(moving) = finish(moving);
end

results.intForce = results.barIntForce + results.sprIntForce;
results.coords = results.nodeLoc(:, :, end);
[results.L, results.theta] = barInfo(results.coords, results.links);
results.status = "OK";
end

function fy = storyForce(p, dimensions, hinges, alpha)
c = p.springParams;
[~, ~, dh] = storyGeometry(dimensions, alpha);
moment = zeros(size(alpha));
for j = 1:numel(alpha)
    for i = hinges
        [~, m] = magneticMultistableHinge(p.kT(i), alpha(j), ...
            p.alpha0(i), c.alpha1, c.alpha2, c.delta, c.period, ...
            c.epsSmooth, c.useAlphaRest, c.alphaRest(i));
        moment(j) = moment(j) + m;
    end
end
% Every roof node moves by the same amount as the unlocked row folds.
fy = moment ./ ((numel(hinges)+1)*dh);
end

function [dx, h, dh] = storyGeometry(d, alpha)
a = d(1);
b = d(2);
w = d(3);
s = d(4);
diagSq = a^2 + b^2 - 2*a*b*cos(alpha);
dx = (diagSq - w^2 - s^2) / (2*w);
h = sqrt(s^2 - dx.^2);
dh = -dx.*a.*b.*sin(alpha) ./ (w*h);
end

function x = squarePose(p, corners, storySprings, dimensions, alpha)
x = p.coords;
for i = 1:numel(alpha)
    n = p.springs(storySprings(i, :), :);
    a = dimensions(i, 1);
    b = dimensions(i, 2);
    [dx, h] = storyGeometry(dimensions(i, :), alpha(i));
    x(corners(i+1, :), :) = x(corners(i, :), :) + [dx, h];

    % Locate each hinge at the intersection of its rigid diagonal arms.
    chord = x(n(:, 3), :) - x(n(:, 1), :);
    diagonal = vecnorm(chord, 2, 2);
    along = (a^2 - b^2 + diagonal.^2) ./ (2*diagonal);
    normal = [-chord(:, 2), chord(:, 1)];
    x(n(:, 2), :) = x(n(:, 1), :) + ...
        (along.*chord + sqrt(a^2 - along.^2).*normal) ./ diagonal;
end
end

function [axial, bar, spring] = constraintForces(p, x, links, map, load)
spring = zeros(numel(p.identity), 1);
for i = 1:p.nSpr
    [~, f] = springStiffness(p.springs(i, :), p.kT(i), p.sprType(i), ...
        x, p.alpha0(i), p.springParams, i);
    dofs = p.mapSprings(i, :);
    spring(dofs) = spring(dofs) + f;
end

% Solve nodal equilibrium for the ideal bar and brace forces. The
% fixed-to-fixed base member has no prescribed axial prestress.
chord = x(links(:, 2), :) - x(links(:, 1), :);
unit = chord ./ vecnorm(chord, 2, 2);
B = zeros(size(links, 1), numel(p.identity));
for i = 1:size(links, 1)
    B(i, map(i, :)) = [-unit(i, :), unit(i, :)];
end
free = 1:p.nFree;
active = any(B(:, free), 2);
axial = zeros(size(links, 1), 1);
axial(active) = B(active, free)' \ (load(free) - spring(free));
bar = B' * axial;
end
