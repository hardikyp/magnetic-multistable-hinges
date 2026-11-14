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
disp("Loading vertical column structure...");
inputStructure = loadVertColumn();
inputStructureName = "VertColBistable";

% Run analysis
disp("Running analysis...");
[results] = solverDCM(inputStructure, 1000);
% [results] = solverALCM(inputStructure, 100000, 0.00001);
% [results] = solverMGDCM(inputStructure, 1000, 0.001);

% Visualize the results of structural analysis
% plotStructure(results, inputStructureName);

% Plot internal vs external energy
% plotEnergy(results);
plotEnergyDisp(results, [1]);
ylim([0 1]);xlim([0 0.09]);

% Plot force vs displacement curve(s) with analytical solution
plotForceDisp(results, [1]);
xlim([0 0.09]); ylim([-100 150]);

% Generate video of deformation, force-disp & energy on one view
% plotResponseVideo(results, inputStructureName, [1]);

disp("Analysis completed! All files saved.");