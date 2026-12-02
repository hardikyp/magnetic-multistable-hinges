%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: October 20, 2025                                                       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% Analyze and plot the response of two stacked square units.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc; clear; close all;
addpath(genpath("core"));
addpath(genpath("post"));
addpath(genpath("solver"));
addpath(genpath("structures"));

% Leave exactly one model and solver pair uncommented.
% analysis = {@loadStackedSquares, @(p) solverALCM(p, 3500, 0.001)};
% analysis = {@loadStackedSquares, @solverStackedSquaresStaged};
% analysis = {@loadStackedSquares, @(p) solverStackedSquaresPreloaded(p, 86.3)};
analysis = {@loadStackedSquares, @solverStackedSquaresAngleHandoff};

% Load test structure
disp("Loading stacked square structure...");
inputStructure = analysis{1}();
inputStructureName = "StackedSquare";

% Plot structure in initial (undeformed) state
% plotUndeformedStructure(inputStructure, inputStructureName);

% Run the selected analysis.
disp("Running analysis...");
results = analysis{2}(inputStructure);

% Generate a structural deformation video.
plotStructure(results, inputStructureName);

roofDofs = results.identity([3, 8], 2);

% Plot internal and external energy versus increment and displacement.
% plotEnergy(results);
plotEnergyDisp(results, roofDofs(1));

% Plot force vs displacement curve(s) with analytical solution
plotForceDisp(results, roofDofs);

% Use "displacement" to plot energy against mean roof displacement.
plotResponseVideo(results, inputStructureName, roofDofs, "displacement");

disp("Analysis completed.");
