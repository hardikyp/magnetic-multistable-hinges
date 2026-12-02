%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot the magnetic multistable torsional hinge constitutive response.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc; close all;

repoRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repoRoot, 'core'));

% Parameters chosen to show repeated qualitative magnetic wells.
k0 = 10;
alpha0 = pi;
alpha1 = deg2rad(30);
alpha2 = 2*pi - alpha1;
delta = deg2rad(15);
period = deg2rad(30);
epsSmooth = 3.1;

% Stay slightly away from the guardrail asymptotes.
epsA = 1e-6;
alpha = linspace(delta + epsA, 2*pi - delta - epsA, 3000);

% Evaluate constitutive law.
Es = magneticMultistableHingeEnergy(k0, alpha, alpha0, alpha1, alpha2, ...
    delta, period, epsSmooth, false, alpha0);
M = zeros(size(alpha));
kT = zeros(size(alpha));
for i = 1:numel(alpha)
    [kT(i), M(i)] = magneticMultistableHinge(k0, alpha(i), alpha0, ...
        alpha1, alpha2, delta, period, epsSmooth, false, alpha0);
end

% Plot.
figure('Color', 'w', 'Position', [100, 100, 1320, 850]);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

alpha3 = period / 2;
changeMarks = magneticChangeMarks(alpha0, alpha1, alpha2, alpha3);
guardMarks = [delta, alpha1, alpha2, 2*pi-delta];
lineColor = [0.10, 0.33, 0.71];

nexttile;
plot(alpha, Es, 'LineWidth', 2.5, 'Color', lineColor);
formatAxes(gca, changeMarks, guardMarks, alpha0, alpha3);
ylabel('Energy, U(\alpha)');
ylim([0, 1]);
yticks([0, 0.375, 0.75]);
title('Magnetic Multistable Hinge Energy');

nexttile;
plot(alpha, M, 'LineWidth', 2.5, 'Color', lineColor);
hold on;
yline(0, '--', 'Color', [0.5, 0.5, 0.5], 'LineWidth', 1.2);
formatAxes(gca, changeMarks, guardMarks, alpha0, alpha3);
ylabel('Moment, M(\alpha)');
ylim([-2.5, 2.5]);
yticks([-1, 0, 1]);
title('Magnetic Restoring Moment');

nexttile;
plot(alpha, kT, 'LineWidth', 2.5, 'Color', lineColor);
hold on;
yline(0, '--', 'Color', [0.5, 0.5, 0.5], 'LineWidth', 1.2);
formatAxes(gca, changeMarks, guardMarks, alpha0, alpha3);
xlabel('\alpha (rad)');
ylabel('Stiffness, k_T(\alpha)');
ylim([-80, 80]);
yticks([-25, 0, 25]);
title('Magnetic Tangent Stiffness');

copygraphics(gcf, 'ContentType', 'vector');
exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), ...
    'magneticMultistableHinge.svg'), 'ContentType', 'vector');

function marks = magneticChangeMarks(alpha0, alpha1, alpha2, alpha3)
left = alpha0:-alpha3:alpha1;
right = alpha0:alpha3:alpha2;
marks = unique(round([left, right, alpha1, alpha2], 12), 'stable');
marks = sort(marks(marks >= alpha1 & marks <= alpha2));
end

function formatAxes(ax, changeMarks, guardMarks, alpha0, alpha3)
hold(ax, 'on');
for x = guardMarks
    xline(ax, x, '--', 'Color', [0.35, 0.35, 0.35], 'LineWidth', 1.1);
end
for x = changeMarks
    xline(ax, x, '--', 'Color', [0.72, 0.72, 0.72], 'LineWidth', 0.9);
end

xlim(ax, [0, 2*pi]);
grid(ax, 'on');
box(ax, 'on');

[tickPos, tickLabels] = magneticTicks(changeMarks, guardMarks, alpha0, alpha3);
xticks(ax, tickPos);
xticklabels(ax, tickLabels);
xtickangle(ax, 20);
set(ax, 'FontSize', 12, 'LineWidth', 1.0, ...
    'GridColor', [0.5, 0.5, 0.5], 'GridAlpha', 0.35);
end

function [tickPos, tickLabels] = magneticTicks(changeMarks, guardMarks, alpha0, alpha3)
rawTicks = [0, guardMarks(1), guardMarks(2), changeMarks, guardMarks(3), ...
            guardMarks(4), 2*pi];
rawLabels = [{'0', '\delta', '\alpha_1'}, ...
             magneticChangeLabels(changeMarks, alpha0, alpha3), ...
             {'\alpha_2', '2\pi-\delta', '2\pi'}];

keep = rawTicks >= 0 & rawTicks <= 2*pi;
rawTicks = rawTicks(keep);
rawLabels = rawLabels(keep);
[rawTicks, idx] = sort(rawTicks);
rawLabels = rawLabels(idx);
[tickPos, uniq] = unique(round(rawTicks, 12), 'stable');
tickLabels = rawLabels(uniq);
end

function labels = magneticChangeLabels(changeMarks, alpha0, alpha3)
labels = cell(size(changeMarks));
for i = 1:numel(changeMarks)
    n = round((changeMarks(i) - alpha0) / alpha3);
    if n == 0
        labels{i} = '\alpha_0';
    elseif n == 1
        labels{i} = '\alpha_0+\alpha_3';
    elseif n == -1
        labels{i} = '\alpha_0-\alpha_3';
    elseif n > 1
        labels{i} = sprintf('\\alpha_0+%d\\alpha_3', n);
    else
        labels{i} = sprintf('\\alpha_0-%d\\alpha_3', abs(n));
    end
end
end
