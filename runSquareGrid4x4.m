%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: December 01, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Analyze and plot the preloaded folding of the 4-by-4 square grid.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc; clear; close all;
addpath('core', 'solver', 'structures', 'post');

inputStructure = loadSquareGrid4x4();
compression = 86.3; % N per roof node at each row transfer
% results = solverStackedSquaresPreloaded(inputStructure, compression);
% For angle-triggered transfers, comment out the preloaded solver call.
results = solverStackedSquaresAngleHandoff(inputStructure);
roofDofs = results.identity(results.cornerNodes(end, :), 2);

plotForceDisp(results, roofDofs, true);
plotEnergyDisp(results, roofDofs);

% Uncomment to export the structural deformation video.
plotStructure(results, "SquareGrid4x4");


% Use "displacement" to plot energy against mean roof displacement.
plotResponseVideo(results, "SquareGrid4x4", roofDofs, "displacement");