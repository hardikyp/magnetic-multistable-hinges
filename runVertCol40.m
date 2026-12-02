%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: November 13, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 
% This script generates 40-magnet magnetic multi-stable torsional spring's 
% response for comparison with theoretical and experimental results.
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc; clear; close all;
addpath(genpath("core"));
addpath(genpath("post"));
addpath(genpath("solver"));
addpath(genpath("structures"));

% Load test structure
disp("Loading vertical column structure...");
inputStructure = loadVertColumn40();
inputStructureName = "VertCol40MagnetHinge";
plotUndeformedStructure(inputStructure, inputStructureName);

% Run analysis
disp("Running analysis...");
[results] = solverDCM(inputStructure, 1000);

% Visualize the results of structural analysis
plotStructure(results, inputStructureName);

% Plot internal vs external energy
% plotEnergy(results);
plotEnergyDisp(results, [1]);
ylim([0 0.25]);xlim([0 0.09]);

% Plot force vs displacement curve(s) with analytical solution
plotForceDisp(results, [1]);
xlim([0 0.09]); ylim([-100 150]);

% Generate video of deformation, force-disp & energy on one view
plotResponseVideo(results, inputStructureName, [1], "displacement");

disp("Analysis completed! All files saved.");