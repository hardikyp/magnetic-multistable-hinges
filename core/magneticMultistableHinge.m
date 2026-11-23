%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: May 25, 2026                                                           %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Smooth magnetic multistable torsional hinge law. Returns scalar tangent
% stiffness and moment values. Strain energy is evaluated in
% magneticMultistableHingeEnergy.
%
% period and the rest angles are in radians; epsSmooth is in degrees.
% useAlphaRest selects alphaRest instead of the geometry-derived alpha0.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [kT, M] = magneticMultistableHinge(k0, alpha, alpha0, ...
    alpha1, alpha2, delta, period, epsSmooth, useAlphaRest, alphaRest)
if useAlphaRest
    alpha0 = alphaRest;
end

K1 = k0 / 1e4;
K2 = k0;
epsSmooth = deg2rad(epsSmooth);

alpha3 = period / 2;

if delta > 0
    epsA = 1e-12;
    alpha = min(max(alpha, delta + epsA), 2*pi - delta - epsA);
end

theta1 = alpha1 - alpha0;
[Mtri1, ktri1] = smoothMagneticBranch(theta1, period, alpha3, K2, epsSmooth);
M1 = K1 * theta1 + Mtri1;
k1 = K1 + ktri1;

theta2 = alpha2 - alpha0;
[Mtri2, ktri2] = smoothMagneticBranch(theta2, period, alpha3, K2, epsSmooth);
M2 = K1 * theta2 + Mtri2;
k2 = K1 + ktri2;

if alpha < alpha1
    aL = pi / (2*(alpha1 - delta));
    xi = aL * (alpha - alpha1);
    M = M1 + (k1/aL) * tan(xi);
    kT = k1 * sec(xi)^2;
elseif alpha <= alpha2
    theta = alpha - alpha0;
    [Mtri, ktri] = smoothMagneticBranch(theta, period, alpha3, K2, epsSmooth);
    M = K1 * theta + Mtri;
    kT = K1 + ktri;
else
    aR = pi / (2*((2*pi - delta) - alpha2));
    xi = aR * (alpha - alpha2);
    M = M2 + (k2/aR) * tan(xi);
    kT = k2 * sec(xi)^2;
end
end

function [Mtri, ktri] = smoothMagneticBranch(theta, period, alpha3, K2, epsSmooth)
phase = mod(abs(theta), period);
xi0 = phase / epsSmooth;
xi1 = (phase - alpha3) / epsSmooth;
xi2 = (phase - period) / epsSmooth;
Mtri = sign(theta) * K2 * (tanh(xi0) - tanh(xi1) + tanh(xi2));
ktri = (K2 / epsSmooth) * (sech(xi0)^2 - sech(xi1)^2 + sech(xi2)^2);
end
