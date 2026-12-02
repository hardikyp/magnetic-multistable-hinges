%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: November 30, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Evaluate the energy histories used by the response plots and video.
%
% Inputs:
% -------
% params (struct): Solver result with nodal forces and displacements.
% numSteps (int): Number of increments included in the histories.
% referenceInitialEnergy (logical): Use the initial stored energy as zero.
%
% Outputs:
% --------
% barEnergy, hingeEnergy, work (double): Histories in joules.
% energy (struct): Absolute bar and spring energy histories.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [barEnergy, hingeEnergy, work, energy] = ...
    responseEnergyHistories(params, numSteps, referenceInitialEnergy)
n = numSteps + 1;
dU = diff(params.U(:, 1:n), 1, 2);
P = params.P(:, 1:n);
meanForce = (P(:, 1:end-1) + P(:, 2:end)) / 2;
work = [0, cumsum(sum(meanForce .* dU, 1))];

if isfield(params, 'barEnergy') && numel(params.barEnergy) >= n
    barEnergy = reshape(params.barEnergy(1:n), 1, []);
else
    F = params.barIntForce(:, 1:n);
    meanForce = (F(:, 1:end-1) + F(:, 2:end)) / 2;
    barEnergy = [0, cumsum(sum(meanForce .* dU, 1))];
end

hingeEnergy = zeros(1, n);
first = 2 - (referenceInitialEnergy || nargout > 3);
for i = first:n
    Es = springEnergy(params.kT, params.alpha(:, i), params.alpha0, ...
        params.sprType, params.springParams);
    hingeEnergy(i) = sum(Es);
end
if nargout > 3
    energy = struct('barEnergy', barEnergy, 'springEnergy', hingeEnergy);
end
if referenceInitialEnergy
    barEnergy = barEnergy - barEnergy(1);
    hingeEnergy = hingeEnergy - hingeEnergy(1);
else
    hingeEnergy(1) = 0;
end
end
