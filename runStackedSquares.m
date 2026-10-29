%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: October 20, 2025                                                       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% This script is to validate the torsional spring unit's performance with
% analytical solution for a vertical column buckling problem. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc; clear; close all;
addpath(genpath("core"));
addpath(genpath("post"));
addpath(genpath("solver"));
addpath(genpath("structures"));

% Load test structure
disp("Loading stacked square structure...");
inputStructure = loadStackedSquares();
inputStructureName = "StackedSquare";
plotUndeformedStructure(inputStructure, inputStructureName);

% Run analysis
disp("Running analysis...");
[results] = solverDCM(inputStructure, 50000);
% [results] = solverALCM(inputStructure, 50000, 0.0001);
% [results] = solverMGDCM(inputStructure, 30000, 0.0001);

% Visualize the results of structural analysis
% plotStructure(results, inputStructureName);

% Plot internal vs external energy
plotEnergy(results);
% plotEnergyDisp(results, [1]);
% ylim([0 0.25]);xlim([0 0.09]);

% Plot force vs displacement curve(s) with analytical solution
plotForceDisp(results, results.identity([3 8], 2));
% xlim([0 0.09]); ylim([-100 150]);

% Generate video of deformation, force-disp & energy on one view
% plotResponseVideo(results, inputStructureName, [1]);

disp("Analysis completed! All files saved.");