%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: November 12, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Evaluates strain energy for each torsional spring using its constitutive law.
%
% Inputs:
% -------
% kT (double): Torsional stiffness of each spring.
% alpha (double): Current relative angle of each spring.
% alpha0 (double): Rest relative angle of each spring.
% sprType (string): Constitutive-law type for each spring.
%
% Outputs:
% --------
% Es (double): Strain energy of each spring.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function Es = springEnergy(kT, alpha, alpha0, sprType)
alpha1 = deg2rad(30);
alpha2 = 2 * pi - alpha1;
delta = deg2rad(15);
nPeaks = 4; epsSmooth = 5;
Es = zeros(size(alpha));

for el = 1:numel(alpha)
    if sprType(el) == "linear"
        Es(el) = 0.5 * kT(el) * (alpha(el) - alpha0(el))^2;
    elseif sprType(el) == "enhanced"
        Es(el) = enrichedSpringEnergy(kT(el), alpha(el), alpha0(el), ...
                                      alpha1, alpha2, delta);
    elseif sprType(el) == "magnetic"
        Es(el) = magneticMultistableHingeEnergy(kT(el), alpha(el), ...
                                                alpha0(el), alpha1, alpha2, ...
                                                delta, nPeaks, epsSmooth);
    end
end
end
