%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Evaluates strain energy for each torsional spring using its constitutive law.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function Es = springEnergy(kT, alpha, alpha0, sprType)
alpha1 = deg2rad(30); alpha2 = 2 * pi - alpha1; delta = deg2rad(25);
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
