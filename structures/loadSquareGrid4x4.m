%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: December 01, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Build a connected 4-by-4 grid using the lower stacked-square cell.
%
% Inputs:
% -------
% None.
%
% Outputs:
% --------
% params (struct): Grid geometry, magnetic hinges, and analysis parameters.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function params = loadSquareGrid4x4()
params = loadStackedSquares();
cellCoords = params.coords;
side = cellCoords(2, :) - cellCoords(1, :);
width = cellCoords(6, 1) - cellCoords(1, 1);
hingeOffset = cellCoords(4, :) - cellCoords(1, :);

% Corner nodes are shared. Each cell has its own diagonal hinge node.
[level, column] = ndgrid(0:4, 0:4);
corners = reshape(1:25, 5, 5);
coords = [level(:)*side(1) + column(:)*width, level(:)*side(2)];
% Number springs left to right within each row, starting at the base.
lowerLeft = reshape(corners(1:4, 1:4).', [], 1);
upperRight = reshape(corners(2:5, 2:5).', [], 1);
hinges = (26:41)';
params.coords = [coords; coords(lowerLeft, :) + hingeOffset];
params.cornerNodes = corners;
params.springs = [lowerLeft, hinges, upperRight];

left = corners(:, 1:4);
right = corners(:, 2:5);
lower = corners(1:4, :);
upper = corners(2:5, :);
params.links = [left(:), right(:); lower(:), upper(:); ...
                lowerLeft, hinges; hinges, upperRight];

params.nNodes = size(params.coords, 1);
params.nBars = size(params.links, 1);
params.nSpr = size(params.springs, 1);
params.A = repmat(params.A(1), params.nBars, 1);
params.E = repmat(params.E(1), params.nBars, 1);
params.kT = repmat(params.kT(1), params.nSpr, 1);
params.sprType = repmat(params.sprType(1), params.nSpr, 1);
rest = params.springParams.alphaRest(1);
params.springParams.alphaRest = repmat(rest, params.nSpr, 1);
params.alpha0 = springInfo(params.coords, params.springs);
[params.L, params.theta] = barInfo(params.coords, params.links);
params.L0 = params.L;
params.theta0 = params.theta;

params.restraint = zeros(params.nNodes, params.nDof);
params.restraint(corners(1, :), :) = 1;
roofForce = params.force(3, 2);
params.force = zeros(params.nNodes, params.nDof);
params.force(corners(end, :), 2) = roofForce;
[params.identity, params.nFree, params.reshapeIdx] = ...
    numberDOF(params.restraint, params.nNodes, params.nDof);
[params.mapBars, params.mapSprings] = ...
    generateMapping(params.identity, params.links, params.springs);
params.idxCtrlU = params.identity(corners(end, 3), 2);
params.deltaU = 2 * params.deltaU;
end
