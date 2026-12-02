%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: December 01, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Plot Bessel force and energy versus displacement for the 4 mm gap.
%
% Inputs:
% -------
% Hardik10MM_FULL_RESULTS.xlsx and Hardik6MM_FULL_RESULTS.xlsx in this folder.
%
% Outputs:
% --------
% One force SVG and one energy SVG per magnet size, saved in this folder.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

theoryDir = fileparts(mfilename('fullpath'));
diameters = [10, 6];
forceTicks = [-150, 0, 200; -100, 0, 150];
energyTicks = [0, 0.2, 0.4, 0.6, 0.8, 1; 0, 0.05, 0.1, 0.15, 0.2, 0.25];
plotNames = {'Force', 'Energy'};
gapLabel = "g = 4 mm";
markerSpacing = 50;  % Target distance along each curve in pixels.

for i = 1:numel(diameters)
    diameter = diameters(i);
    filename = sprintf('Hardik%dMM_FULL_RESULTS.xlsx', diameter);
    workbook = fullfile(theoryDir, filename);
    force = readtable(workbook, 'Sheet', 'InstronForce', 'TextType', 'string');
    energy = readtable(workbook, 'Sheet', 'Energy', 'TextType', 'string');

    for k = 1:numel(plotNames)
        fig(k) = figure('Color', 'white');
        ax(k) = axes('Parent', fig(k));
        hold(ax(k), 'on');
    end

    forceRows = endsWith(force.Design, ", " + gapLabel);
    energyRows = endsWith(energy.Design, ", " + gapLabel);
    displacement = force.delta_mm(forceRows);

    % The workbook generator samples both grids uniformly over the same
    % displacement interval and records only the angles on the energy grid.
    energyDisplacement = linspace(displacement(1), displacement(end), ...
        nnz(energyRows));
    plot(ax(1), displacement, force.InstronForce_Bessel_N(forceRows), ...
        'LineWidth', 1.5, 'DisplayName', gapLabel, ...
        'Marker', 'o', 'MarkerFaceColor', [1 0.5 0], ...
        'MarkerEdgeColor', 'none', 'MarkerSize', 12);
    plot(ax(2), energyDisplacement, energy.Energy_Bessel_J(energyRows), ...
        'LineWidth', 1.5, 'DisplayName', gapLabel, ...
        'Marker', 'o', 'MarkerFaceColor', [1 0.5 0], ...
        'MarkerEdgeColor', 'none', 'MarkerSize', 12);

    ylim(ax(1), forceTicks(i, [1, 3]));
    yticks(ax(1), forceTicks(i, :));
    yticks(ax(2), energyTicks(i, :));
    ylabel(ax(1), 'Force (N)');
    ylabel(ax(2), 'Energy (J)');

    set(ax, 'XLim', [0, 90], 'XTick', [0, 30, 60, 90], 'Box', 'on', ...
        'XGrid', 'on', 'YGrid', 'on', 'FontName', 'Arial', 'FontSize', 12);
    for k = 1:numel(plotNames)
        xlabel(ax(k), 'Displacement (mm)');
        title(ax(k), sprintf('%d mm magnets', diameter));
        drawnow;

        axesPixels = getpixelposition(ax(k));
        xScale = axesPixels(3) / diff(xlim(ax(k)));
        yScale = axesPixels(4) / diff(ylim(ax(k)));
        for curve = ax(k).Children.'
            x = curve.XData(:).';
            y = curve.YData(:).';
            segmentLengths = hypot(xScale * diff(x), yScale * diff(y));
            distance = [0, cumsum(segmentLengths)];
            intervals = max(1, round(distance(end) / markerSpacing));
            markers = linspace(0, distance(end), intervals + 1);

            % Insert marker positions while keeping the original vertices.
            [~, samples, indices] = unique([distance, markers], 'first');
            x = [x, interp1(distance, x, markers)];
            y = [y, interp1(distance, y, markers)];
            set(curve, 'XData', x(samples), 'YData', y(samples), ...
                'MarkerIndices', indices(numel(distance) + 1:end));
        end

        legend(ax(k), 'Location', 'best', 'Box', 'off');
        svg = sprintf('%s%dMM.svg', plotNames{k}, diameter);
        exportgraphics(fig(k), fullfile(theoryDir, svg), ...
            'ContentType', 'vector');
    end
end
