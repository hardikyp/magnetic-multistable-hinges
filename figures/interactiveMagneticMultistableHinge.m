function interactiveMagneticMultistableHinge
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Interactive explorer for the smooth magnetic multistable torsional hinge law.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

repoRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repoRoot, 'core'));

defaults = struct( ...
    'k0', 10.0, ...
    'nPeaks', 1, ...
    'epsSmooth', 3.0, ...
    'alpha0', pi, ...
    'alpha1', deg2rad(30), ...
    'alpha2', 2*pi - deg2rad(30), ...
    'delta', deg2rad(15));

state = defaults;

fig = uifigure('Name', 'Interactive Magnetic Multistable Hinge', ...
               'Position', [80, 60, 1420, 840], ...
               'Color', [1, 1, 1]);

mainGrid = uigridlayout(fig, [1, 2]);
mainGrid.ColumnWidth = {390, '1x'};
mainGrid.RowHeight = {'1x'};

controlPanel = uipanel(mainGrid, 'Title', 'Control Knobs');
controlPanel.Layout.Row = 1;
controlPanel.Layout.Column = 1;

plotPanel = uipanel(mainGrid, 'Title', 'Response');
plotPanel.Layout.Row = 1;
plotPanel.Layout.Column = 2;

ctrlGrid = uigridlayout(controlPanel, [11, 3]);
ctrlGrid.ColumnWidth = {'1.15x', '2.2x', 78};
ctrlGrid.RowHeight = [{24}, repmat({29}, 1, 7), {34}, {92}, {'1x'}];
ctrlGrid.Padding = [8, 8, 8, 8];
ctrlGrid.RowSpacing = 7;
ctrlGrid.ColumnSpacing = 8;

controls = struct();

hdr = uilabel(ctrlGrid, 'Text', 'Parameters (angles in deg, backend uses rad)', ...
    'FontWeight', 'bold', 'HorizontalAlignment', 'left');
hdr.Layout.Row = 1;
hdr.Layout.Column = [1, 3];

row = 2;
addControl('k0', 'k0', 0.05, 40.0, row, false); row = row + 1;
addControl('nPeaks', 'nPeaks', 1, 8, row, false); row = row + 1;
addControl('epsSmooth', 'epsSmooth (deg)', 0.25, 15.0, row, false); row = row + 1;
addControl('alpha0', 'alpha0 (deg)', 0.0, 360.0, row, true); row = row + 1;
addControl('alpha1', 'alpha1 (deg)', 0.0, 170.0, row, true); row = row + 1;
addControl('alpha2', 'alpha2 (deg)', 190.0, 360.0, row, true); row = row + 1;
addControl('delta', 'delta (deg)', 0.0, 40.0, row, true); row = row + 1;

resetBtn = uibutton(ctrlGrid, 'Text', 'Reset Defaults', 'ButtonPushedFcn', @onReset);
resetBtn.Layout.Row = row;
resetBtn.Layout.Column = [1, 3];

summaryArea = uitextarea(ctrlGrid, 'Editable', 'off');
summaryArea.Layout.Row = row + 1;
summaryArea.Layout.Column = [1, 3];

plotGrid = uigridlayout(plotPanel, [3, 1]);
plotGrid.RowHeight = {'1x', '1x', '1x'};
plotGrid.ColumnWidth = {'1x'};
plotGrid.Padding = [8, 8, 8, 8];
plotGrid.RowSpacing = 8;

axU = uiaxes(plotGrid);
axM = uiaxes(plotGrid);
axK = uiaxes(plotGrid);

ylabel(axU, 'U');
ylabel(axM, 'M');
ylabel(axK, 'k_T');
xlabel(axK, '\alpha (rad)');
title(axU, 'magneticMultistableHinge');

refreshUI();

    function addControl(name, labelText, minValue, maxValue, rowIndex, isAngle)
        label = uilabel(ctrlGrid, 'Text', labelText, 'HorizontalAlignment', 'right');
        label.Layout.Row = rowIndex;
        label.Layout.Column = 1;

        if isAngle
            valueDisp = rad2deg(state.(name));
        else
            valueDisp = state.(name);
        end

        slider = uislider(ctrlGrid, ...
            'Limits', [minValue, maxValue], ...
            'Value', valueDisp, ...
            'MajorTicks', []);
        slider.Layout.Row = rowIndex;
        slider.Layout.Column = 2;

        edit = uieditfield(ctrlGrid, 'numeric', ...
            'Limits', [minValue, maxValue], ...
            'Value', valueDisp, ...
            'ValueDisplayFormat', '%.5g');
        edit.Layout.Row = rowIndex;
        edit.Layout.Column = 3;

        slider.ValueChangedFcn = @(src, evt) onControlChanged(name, src.Value, 'slider'); %#ok<NASGU>
        edit.ValueChangedFcn = @(src, evt) onControlChanged(name, src.Value, 'edit'); %#ok<NASGU>

        controls.(name) = struct('slider', slider, 'edit', edit, 'isAngle', isAngle);
    end

    function onControlChanged(name, newValue, source)
        if strcmp(name, 'nPeaks')
            newValue = round(newValue);
        end

        if controls.(name).isAngle
            state.(name) = deg2rad(newValue);
        else
            state.(name) = newValue;
        end

        if ~strcmp(source, 'slider')
            controls.(name).slider.Value = newValue;
        end
        if ~strcmp(source, 'edit')
            controls.(name).edit.Value = newValue;
        end

        refreshUI();
    end

    function onReset(~, ~)
        state = defaults;
        names = fieldnames(controls);
        for i = 1:numel(names)
            nm = names{i};
            if controls.(nm).isAngle
                valueDisp = rad2deg(state.(nm));
            else
                valueDisp = state.(nm);
            end
            controls.(nm).slider.Value = valueDisp;
            controls.(nm).edit.Value = valueDisp;
        end
        refreshUI();
    end

    function refreshUI()
        epsA = 1e-6;
        alpha = linspace(state.delta + epsA, 2*pi - state.delta - epsA, 3000);
        ylimIdx = alpha >= state.alpha1 & alpha <= state.alpha2;
        U = magneticMultistableHingeEnergy(state.k0, alpha, state.alpha0, ...
            state.alpha1, state.alpha2, state.delta, state.nPeaks, state.epsSmooth);

        M = zeros(size(alpha));
        kT = zeros(size(alpha));
        for j = 1:numel(alpha)
            [kT(j), M(j)] = magneticMultistableHinge(state.k0, alpha(j), ...
                state.alpha0, state.alpha1, state.alpha2, state.delta, ...
                state.nPeaks, state.epsSmooth);
        end

        drawPlots(alpha, U, M, kT, ylimIdx);
        updateSummary();
    end

    function drawPlots(alpha, U, M, kT, ylimIdx)
        lineColor = [0.10, 0.33, 0.71];
        guardColor = [0.35, 0.35, 0.35];
        peakColor = [0.75, 0.75, 0.75];
        period = (state.alpha2 - state.alpha0) / state.nPeaks;
        alpha3 = period / 2;
        xPeaks = state.alpha0 + (-24:24) * alpha3;
        xPeaks = xPeaks(xPeaks >= state.alpha1 & xPeaks <= state.alpha2);
        xGuards = [state.delta, state.alpha1, state.alpha2, 2*pi-state.delta];

        cla(axU);
        plot(axU, alpha, U, 'LineWidth', 2.0, 'Color', lineColor);
        decorateAxis(axU, xGuards, xPeaks, guardColor, peakColor);
        setRobustYLim(axU, U(ylimIdx));
        ylabel(axU, 'U');
        title(axU, sprintf('magneticMultistableHinge, \\epsilon_s = %.3g deg', state.epsSmooth));

        cla(axM);
        plot(axM, alpha, M, 'LineWidth', 2.0, 'Color', lineColor);
        hold(axM, 'on');
        yline(axM, 0, '--', 'Color', [0.50, 0.50, 0.50]);
        decorateAxis(axM, xGuards, xPeaks, guardColor, peakColor);
        setRobustYLim(axM, M(ylimIdx));
        ylabel(axM, 'M');

        cla(axK);
        plot(axK, alpha, kT, 'LineWidth', 2.0, 'Color', lineColor);
        hold(axK, 'on');
        yline(axK, 0, '--', 'Color', [0.50, 0.50, 0.50]);
        decorateAxis(axK, xGuards, xPeaks, guardColor, peakColor);
        setRobustYLim(axK, kT(ylimIdx));
        xlabel(axK, '\alpha (rad)');
        ylabel(axK, 'k_T');
    end

    function decorateAxis(ax, xGuards, xPeaks, guardColor, peakColor)
        hold(ax, 'on');
        for x = xGuards
            xline(ax, x, '--', 'Color', guardColor, 'LineWidth', 1.1);
        end
        for x = xPeaks
            xline(ax, x, '--', 'Color', peakColor, 'LineWidth', 0.9);
        end

        [tickPos, tickLabels] = buildTicks();
        xlim(ax, [0, 2*pi]);
        grid(ax, 'on');
        box(ax, 'on');
        ax.XTick = tickPos;
        ax.XTickLabel = tickLabels;
        ax.XTickLabelRotation = 20;
        ax.FontSize = 11;
    end

    function [tickPos, tickLabels] = buildTicks()
        period = (state.alpha2 - state.alpha0) / state.nPeaks;
        alpha3 = period / 2;
        rawTicks = [0, state.delta, state.alpha1, state.alpha0-alpha3, ...
                    state.alpha0, state.alpha0+alpha3, state.alpha2, ...
                    2*pi-state.delta, 2*pi];
        rawLabels = {'0', '\delta', '\alpha_1', '\alpha_0-\alpha_3', ...
                     '\alpha_0', '\alpha_0+\alpha_3', '\alpha_2', ...
                     '2\pi-\delta', '2\pi'};
        keep = rawTicks >= 0 & rawTicks <= 2*pi;
        rawTicks = rawTicks(keep);
        rawLabels = rawLabels(keep);
        [rawTicks, idx] = sort(rawTicks);
        rawLabels = rawLabels(idx);
        [tickPos, uniq] = unique(rawTicks, 'stable');
        tickLabels = rawLabels(uniq);
    end

    function updateSummary()
        period = (state.alpha2 - state.alpha0) / state.nPeaks;
        alpha3 = period / 2;
        summaryArea.Value = { ...
            sprintf('period = %.6g rad', period), ...
            sprintf('alpha3 = period/2 = %.6g rad', alpha3), ...
            sprintf('nPeaks = %d', state.nPeaks), ...
            sprintf('epsSmooth = %.6g deg', state.epsSmooth)};
    end
end

function setRobustYLim(ax, values)
values = values(isfinite(values));
if isempty(values)
    return
end

values = sort(values(:));
n = numel(values);
lo = values(max(1, round(0.01*n)));
hi = values(min(n, round(0.99*n)));
if hi <= lo
    lo = values(1);
    hi = values(end);
end
pad = 0.10 * max(hi - lo, 1e-9);
ylim(ax, [lo - pad, hi + pad]);
end
