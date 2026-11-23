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
% springParams (struct): Constitutive-law parameters loaded with the structure.
%
% Outputs:
% --------
% Es (double): Strain energy of each spring.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function Es = springEnergy(kT, alpha, alpha0, sprType, springParams)
Es = zeros(size(alpha));

for el = 1:numel(alpha)
    rest = alpha0(el);
    if springParams.useAlphaRest
        rest = springParams.alphaRest(el);
    end

    if sprType(el) == "linear"
        Es(el) = 0.5 * kT(el) * (alpha(el) - rest)^2;
    elseif sprType(el) == "enhanced"
        Es(el) = enrichedSpringEnergy(kT(el), alpha(el), rest, ...
            springParams.alpha1, springParams.alpha2, springParams.delta);
    elseif sprType(el) == "magnetic"
        Es(el) = magneticMultistableHingeEnergy(kT(el), alpha(el), ...
            alpha0(el), springParams.alpha1, springParams.alpha2, ...
            springParams.delta, springParams.period, ...
            springParams.epsSmooth, springParams.useAlphaRest, ...
            springParams.alphaRest(el));
    end
end
end
