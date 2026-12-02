 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: January 29, 2026                                                     %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% This function loads two stacked square units.
%
% Outputs:
% --------
% params (struct): Loads all structural and analysis parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [params] = loadStackedSquares()
links = [1, 2;
         1, 4;
         1, 6;
         2, 3;
         2, 5;
         2, 7;
         3, 8;
         4, 7;
         5, 8;
         6, 7;
         7, 8];

springs = [1, 4, 7;
           2, 5, 8];

sprType = ["magnetic";
           "magnetic"];

% Prescribed rest angles, in the same order as springs.
alphaRest = deg2rad([210;
                     210]);

coords = [0,       0;
          -0.0670, 0.9978;
          -0.1340, 1.9955;
          0.3328,  0.6239;
          0.2658,  1.6216;
          1,       0;
          0.9330,  0.9978;
          0.8660,       1.9955];

restraint = [1, 1;
             0, 0;
             0, 0;
             0, 0;
             0, 0;
             1, 1;
             0, 0;
             0, 0];

force = [0, 0;
         0, 0;
         0, -1000;
         0, 0;
         0, 0;
         0, 0;
         0, 0;
         0, -1000];

A = [0.5;
     0.5;
     0.5;
     0.5;
     0.5;
     0.5;
     0.5;
     0.5;
     0.5;
     0.5; 
     0.5];

E = [3000000000;
     3000000000;
     3000000000;
     3000000000;
     3000000000;
     3000000000;
     3000000000;
     3000000000;
     3000000000;
     3000000000;
     3000000000];

[L, theta] = barInfo(coords, links);
L0 = L;
theta0 = theta;

kT = [6;
      6];

% Constitutive-law parameters for the springs in this structure.
% Angles are in radians, except epsSmooth, which is in degrees.
springParams = struct('alpha1', deg2rad(30), ...
                      'alpha2', deg2rad(330), ...
                      'delta', deg2rad(15), ...
                      'period', deg2rad(30), ...
                      'useAlphaRest', true, ...
                      'alphaRest', alphaRest, ...
                      'epsSmooth', 4.8);

alpha0 = springInfo(coords, springs);

[nNodes, nDof] = size(restraint);
nBars = size(links, 1);
nSpr = size(springs, 1);

[identity, nFree, reshapeIdx] = numberDOF(restraint, nNodes, nDof);
[mapBars, mapSprings] = generateMapping(identity, links, springs);

idxCtrlU = controlDisplacement(3, 2, identity, nNodes, nDof, nFree);
deltaU = -1.5;

params = struct('links', links, ...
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
                'springParams', springParams, ...
                'alpha0', alpha0, ...
                'identity', identity, ...
                'nNodes', nNodes, ...
                'nDof', nDof, ...
                'nBars', nBars, ...
                'nSpr', nSpr, ...
                'nFree', nFree, ...
                'reshapeIdx', reshapeIdx, ...
                'mapBars', mapBars, ...
                'mapSprings', mapSprings, ...
                'idxCtrlU', idxCtrlU, ...
                'deltaU', deltaU);
end
