%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: February 20, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% This function is an implementation of the Displacement Control Method (DCM)
% iterative-corrective scheme for non-linear analysis of structures.
%
% Inputs:
% -------
% params (struct): Structural information like nodes, coordinates, material 
%                  properties, etc.
%
% Outputs:
% --------
% outParams (struct): Sructural deformation behaviour and other information 
%                     like forces, displacements, etc.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [outParams] = solverDCM(params, maxIncr)
if nargin < 2 || isempty(maxIncr), maxIncr = 1000; end

% Unpack encapsulated input parameters
links = params.links;
springs = params.springs;
sprType = params.sprType;
coords = params.coords;
restraint = params.restraint;
force = params.force;
A = params.A;
E = params.E;
L = params.L;
L0 = params.L0;
theta = params.theta;
theta0 = params.theta0;
kT = params.kT;
alpha0 = params.alpha0;
springParams = params.springParams;
identity = params.identity;
nNodes = params.nNodes;
nDof = params.nDof;
nBars = params.nBars;
nSpr = params.nSpr;
nFree = params.nFree;
reshapeIdx = params.reshapeIdx;
mapBars = params.mapBars;
mapSprings = params.mapSprings;
idxCtrlU = params.idxCtrlU;
deltaU = params.deltaU;
deltaUStep = deltaU / maxIncr;

% System load vector to get PRef
PRef = loadVector(force, reshapeIdx);

% Initilize simulation parameters
maxIter = 1000;
minIter = 3;
% dirSign = 1;
errTol = 1e-7;

lambda = zeros(maxIter, maxIncr);
dU = zeros(nNodes * nDof, maxIter, maxIncr);
dUR = zeros(nFree, maxIter, maxIncr);
dUP = zeros(nFree, maxIter, maxIncr);
U = zeros(nNodes * nDof, maxIncr + 1);
dP = zeros(nNodes * nDof, maxIter, maxIncr);
P = zeros(nNodes * nDof, maxIncr + 1);
alpha = zeros(nSpr, maxIncr + 1);
barIntForce = zeros(nNodes * nDof, maxIncr + 1);
sprIntForce = zeros(nNodes * nDof, maxIncr + 1);
intForce = zeros(nNodes * nDof, maxIncr + 1);
axialF = zeros(nBars, maxIncr + 1);
nodeLoc = zeros(nNodes, nDof, maxIncr + 1);
nodeForce = zeros(nNodes, nDof, maxIncr + 1);
nodeLoc(:, :, 1) = coords;
alpha(:, 1) = alpha0;
coordsPrev = coords;

for i = 1:maxIncr
    j = 1;
    err = 10;
    
    % Prepare internal force counters for next increment
    axialF(:, i + 1) = axialF(:, i);
    barIntForce(:, i + 1) = barIntForce(:, i);
    R = zeros(nFree, 1);

    while (err > errTol || j <= minIter) && (j <= maxIter)
        % Generate stiffness matrix
        [kSystem, intF, axialF] = globalStiffness(coords, coordsPrev, ...
                                                  springs, sprType, nDof, nBars, ...
                                                  nNodes, nSpr, A, E, L, ...
                                                  L0, theta, kT, alpha0, ...
                                                  springParams, ...
                                                  reshapeIdx, mapBars, ...
                                                  mapSprings, axialF, i);
        [Kff, ~] = partitionStiffness(kSystem, nFree);

        % Update internal member forces based on dDelta applied
        barIntForce(:, i + 1) = barIntForce(:, i + 1) + intF(:, 1);
        sprIntForce(:, i + 1) = intF(:, 2);
        intForce(:, i + 1) = barIntForce(:, i + 1) + sprIntForce(:, i + 1);

        % Residual calculation
        if j > 1
            R = P(1:nFree, i + 1) - intForce(1:nFree, i + 1);
        end
        dUR(:, j, i) = Kff \ R;
        dUP(:, j, i) = Kff \ PRef(1:nFree);

        % Load factor update
        if j == 1
            % if i > 1
            %     % Check for a change in the direction of loading
            %     dUi_1 = U(1:nFree, i) - U(1:nFree, i-1);
            %     if dot(dUi_1, dUP(:, j, i)) < 0
            %         dirSign = -1;
            %     else
            %         dirSign = 1;
            %     end
            % end
            % lambda(j, i) = dirSign * deltaU / dUP(idxCtrlU, j, i);
            % DCM prescribes the signed control-displacement step at every
            % increment.  deltaU is the total requested displacement. At a
            % load limit point dUP(idxCtrlU) reverses,
            % which makes lambda reverse automatically (Leon et al.,
            % Eq. 25).  Do not reverse deltaU based on the full tangent
            % vector: that would trace the controlled displacement backward
            % and suppress the required load-direction switch.
            lambda(j, i) = deltaUStep / dUP(idxCtrlU, j, i);
        else
            lambda(j, i) = -dUR(idxCtrlU, j, i) / dUP(idxCtrlU, j, i);
        end

        dU(1:nFree, j, i) = lambda(j, i) * dUP(:, j, i) + dUR(:, j, i);
        dP(:, j, i) = lambda(j, i) * PRef;

        % Update coordinates, bar lengths, forces and displacements
        coordsPrev = coords;
        coords = coords + reshape(dU(reshapeIdx, j, i), nDof, nNodes).';
        [L, theta] = barInfo(coords, links);
        alpha(:, i + 1) = springInfo(coords, springs);

        U(:, i + 1) = U(:, i) + sum(dU(:, 1:j, i), [2]);
        P(:, i + 1) = P(:, i) + sum(dP(:, 1:j, i), [2]);

        % Error calculation
        if j > 1
            trackedDisp = dU(:, j, i) / sqrt(nFree) / max(abs(U(:, i + 1)));
            err = max(norm(R) / norm(PRef(1:nFree)), norm(trackedDisp));
        end

        j = j + 1;
    end

    % Print progress
    fprintf('Incr: %02d, Iter: %02d, Err: %.7f\n', i, j, err);

    % Add reaction forces to the global force vector
    P(nFree+1:end, i+1) = intForce(nFree+1:end, i+1);
    
    % Store updated node locations and forces at the end of increment
    nodeLoc(:, :, i + 1) = coords;
    nodeForce(:, :, i + 1) = reshape(P(reshapeIdx, i + 1), nDof, nNodes).';
end

% Encapsulate results
outParams = struct('links', links, ...
                'springs', springs, ...
                'sprType', sprType, ...
                'coords', coords, ...
                'restraint', restraint, ...
                'force', force, ...
                'A', A, ...
                'E', E, ...
                'L', L, ...
                'L0', L0, ...
                'theta', theta, ...
                'theta0', theta0, ...
                'kT', kT, ...
                'alpha0', alpha0, ...
                'springParams', springParams, ...
                'alpha', alpha, ...
                'identity', identity, ...
                'nNodes', nNodes, ...
                'nDof', nDof, ...
                'nBars', nBars, ...
                'nSpr', nSpr, ...
                'nFree', nFree, ...
                'reshapeIdx', reshapeIdx, ...
                'mapBars', mapBars, ...
                'mapSprings', mapSprings, ...
                ... % --- Results --- %
                'numSteps', maxIncr, ...
                'P', P, ...
                'U', U, ...
                'nodeForce', nodeForce, ...
                'nodeLoc', nodeLoc, ...
                'sprIntForce', sprIntForce, ...
                'barIntForce', barIntForce, ...
                'intForce', intForce);
end
