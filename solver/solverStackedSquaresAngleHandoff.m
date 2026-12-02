%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: December 01, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Fold rigid-bar rows from top to bottom, transferring braces at hinge limits.
%
% Inputs:
% -------
% params (struct): Magnetic model from loadStackedSquares or loadSquareGrid4x4.
%
% Outputs:
% --------
% results (struct): Nodal response and ideal constraint force histories.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function results = solverStackedSquaresAngleHandoff(params)
if any(params.sprType ~= "magnetic")
    error('solverStackedSquaresAngleHandoff:SpringType', ...
        'The angle-handoff solver requires magnetic hinges.')
end

corners = [1, 6; 2, 7; 3, 8];
if isfield(params, 'cornerNodes')
    corners = params.cornerNodes;
end
nRows = size(corners, 1) - 1;
nRoof = size(corners, 2);
rowSprings = reshape(1:params.nSpr, nRoof-1, nRows)';
firstSpring = rowSprings(:, 1);
direction = sign(params.alpha0(firstSpring) - pi);
limit = repmat(deg2rad(30), nRows, 1);
limit(direction > 0) = deg2rad(330);
rest = params.alpha0;
if params.springParams.useAlphaRest
    rest = params.springParams.alphaRest;
end

% Measure the arms, width and side of the first cell in each row.
x = params.coords;
springs = params.springs(firstSpring, :);
braceLinks = springs(:, [1, 3]);
a = vecnorm(x(springs(:, 1), :) - x(springs(:, 2), :), 2, 2);
b = vecnorm(x(springs(:, 3), :) - x(springs(:, 2), :), 2, 2);
w = vecnorm(x(corners(1:end-1, 2), :) - x(corners(1:end-1, 1), :), 2, 2);
s = vecnorm(diff(x(corners(:, 1), :), 1, 1), 2, 2);
dimensions = [a, b, w, s];
diagonal = 2*any(braceLinks == corners(1:end-1, 1), 2) - 1;

% Each row starts at the roof force calculated at the prior row's limit.
open = zeros(nRows, 1);
handoffForce = 0;
for row = nRows:-1:1
    hinges = rowSprings(row, :);
    fy = @(angle) rowForce(params, dimensions(row, :), hinges, angle);
    bracket = sort(rest(hinges(1)) + direction(row)*deg2rad([0.001, 0.1]));
    open(row) = fzero(@(angle) fy(angle) - handoffForce, bracket);
    handoffForce = fy(limit(row));
end

samples = 2001;
n = nRows * samples;
nDof = numel(params.identity);
results = params;
results.alpha = zeros(params.nSpr, n);
results.stage = repelem(1:nRows, samples);
results.braceLinks = braceLinks;
results.referenceInitialEnergy = true;
results.PRef = loadVector(params.force, params.reshapeIdx);
results.numSteps = n - 1;
results.barEnergy = zeros(1, n);
results.nodeLoc = zeros(params.nNodes, params.nDof, n);
results.nodeForce = zeros(params.nNodes, params.nDof, n);
results.U = zeros(nDof, n);
results.P = zeros(nDof, n);
results.barIntForce = zeros(nDof, n);
results.sprIntForce = zeros(nDof, n);
results.axialF = zeros(params.nBars, n);
results.braceAxialF = zeros(nRows-1, n);
roof = params.identity(corners(end, :), 2);
fixed = params.nFree+1:nDof;
start = gridPose(params, corners, rowSprings, dimensions, diagonal, open);

angles = open;
for stage = 1:nRows
    row = nRows + 1 - stage;
    hinges = rowSprings(row, :);
    steps = (stage-1)*samples + (1:samples);
    rowAngles = repmat(angles, 1, samples);
    rowAngles(row, :) = linspace(open(row), limit(row), samples);
    results.alpha(:, steps) = repelem(rowAngles, nRoof-1, 1);
    [~, ~, dh] = rowGeometry(dimensions(row, :), rowAngles(row, :));
    activeLinks = [params.links; braceLinks((1:nRows) ~= row, :)];
    map = generateMapping(params.identity, activeLinks, params.springs);
    for j = 1:samples
        k = steps(j);
        x = gridPose(params, corners, rowSprings, dimensions, diagonal, ...
            rowAngles(:, j));
        m = hingeMoments(params, 1:params.nSpr, results.alpha(:, k));
        results.P(roof, k) = sum(m(hinges)) / (nRoof*dh(j));
        [axial, bar, spring] = constraintForces(params, x, m, ...
            activeLinks, map, results.P(:, k));
        results.nodeLoc(:, :, k) = x;
        results.U(:, k) = loadVector(x - start, params.reshapeIdx);
        results.axialF(:, k) = axial(1:params.nBars);
        results.braceAxialF(:, k) = axial(params.nBars+1:end);
        results.barIntForce(:, k) = bar;
        results.sprIntForce(:, k) = spring;
        results.P(fixed, k) = bar(fixed) + spring(fixed);
        results.nodeForce(:, :, k) = reshape( ...
            results.P(params.reshapeIdx, k), params.nDof, params.nNodes)';
    end
    angles(row) = limit(row);
end

results.intForce = results.barIntForce + results.sprIntForce;
results.coords = results.nodeLoc(:, :, end);
[results.L, results.theta] = barInfo(results.coords, results.links);
results.status = "OK";
end

function fy = rowForce(p, dimensions, hinges, angle)
[~, ~, dh] = rowGeometry(dimensions, angle);
m = hingeMoments(p, hinges, repmat(angle, size(hinges)));
% The sum of the hinge moments does work against all vertical roof forces.
fy = sum(m) / ((numel(hinges)+1)*dh);
end

function m = hingeMoments(p, hinges, angles)
c = p.springParams;
m = zeros(size(angles));
for j = 1:numel(hinges)
    i = hinges(j);
    [~, m(j)] = magneticMultistableHinge(p.kT(i), angles(j), p.alpha0(i), ...
        c.alpha1, c.alpha2, c.delta, c.period, c.epsSmooth, ...
        c.useAlphaRest, c.alphaRest(i));
end
end

function [dx, h, dh] = rowGeometry(d, angle)
a = d(1);
b = d(2);
w = d(3);
s = d(4);
diagSq = a^2 + b^2 - 2*a*b*cos(angle);
dx = (diagSq - w^2 - s^2) / (2*w);
h = sqrt(s^2 - dx.^2);
dh = -dx.*a.*b.*sin(angle) ./ (w*h);
end

function x = gridPose(p, corners, rowSprings, dimensions, diagonal, angles)
x = p.coords;
for row = 1:numel(angles)
    n = p.springs(rowSprings(row, :), :);
    d = dimensions(row, :);
    [dx, h] = rowGeometry(d, angles(row));
    x(corners(row+1, :), :) = x(corners(row, :), :) + [diagonal(row)*dx, h];

    % Select the arm intersection that gives the prescribed hinge orientation.
    chord = x(n(:, 3), :) - x(n(:, 1), :);
    length = vecnorm(chord, 2, 2);
    along = (d(1)^2 - d(2)^2 + length.^2) ./ (2*length);
    normal = -sign(sin(angles(row))) * [-chord(:, 2), chord(:, 1)];
    x(n(:, 2), :) = x(n(:, 1), :) + ...
        (along.*chord + sqrt(d(1)^2 - along.^2).*normal) ./ length;
end
end

function [axial, bar, spring] = constraintForces(p, x, m, links, map, load)
spring = zeros(numel(p.identity), 1);
N = [0 -1; 1 0];
for i = 1:p.nSpr
    n = p.springs(i, :);
    a = (x(n(1), :) - x(n(2), :))';
    b = (x(n(3), :) - x(n(2), :))';
    dofs = p.mapSprings(i, :);
    % Use the same moment as the roof load at the exact prescribed angle.
    spring(dofs) = spring(dofs) + m(i)*gradientAlpha(a, b, N, ...
        norm(a), norm(b));
end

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
