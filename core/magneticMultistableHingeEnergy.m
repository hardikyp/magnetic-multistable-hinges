%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: May 25, 2026                                                           %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Evaluate strain energy for the smooth magnetic multistable torsional hinge
% law.
%
% period and the rest angles are in radians; epsSmooth is in degrees.
% useAlphaRest selects alphaRest instead of the geometry-derived alpha0.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Es = magneticMultistableHingeEnergy(k0, alpha, alpha0, ...
    alpha1, alpha2, delta, period, epsSmooth, useAlphaRest, alphaRest)
if useAlphaRest
    alpha0 = alphaRest;
end

K1 = k0 / 1e4;
K2 = k0;
epsSmooth = deg2rad(epsSmooth);

if delta > 0
    epsA = 1e-12;
    alpha = min(max(alpha, delta + epsA), 2*pi - delta - epsA);
end

if isscalar(alpha1),    alpha1    = alpha1   *ones(size(alpha)); end
if isscalar(alpha2),    alpha2    = alpha2   *ones(size(alpha)); end
if isscalar(alpha0),    alpha0    = alpha0   *ones(size(alpha)); end
if isscalar(K1),        K1        = K1       *ones(size(alpha)); end
if isscalar(K2),        K2        = K2       *ones(size(alpha)); end
if isscalar(epsSmooth), epsSmooth = epsSmooth*ones(size(alpha)); end

alpha3 = period / 2;

Es = zeros(size(alpha));
Lidx = alpha < alpha1;
Midx = alpha >= alpha1 & alpha <= alpha2;
Ridx = alpha > alpha2;

theta1 = alpha1 - alpha0;
[Utri1, Mtri1, ktri1] = smoothMagneticEnergyBranch(theta1, period, alpha3, K2, epsSmooth);
U1 = 0.5 * K1 .* theta1.^2 + Utri1;
M1 = K1 .* theta1 + Mtri1;
k1 = K1 + ktri1;

theta2 = alpha2 - alpha0;
[Utri2, Mtri2, ktri2] = smoothMagneticEnergyBranch(theta2, period, alpha3, K2, epsSmooth);
U2 = 0.5 * K1 .* theta2.^2 + Utri2;
M2 = K1 .* theta2 + Mtri2;
k2 = K1 + ktri2;

theta = alpha - alpha0;
[Utri, ~, ~] = smoothMagneticEnergyBranch(theta, period, alpha3, K2, epsSmooth);

aL = pi ./ (2*(alpha1 - delta));
aR = pi ./ (2*((2*pi - delta) - alpha2));

Es(Lidx) = U1(Lidx) + M1(Lidx).*(alpha(Lidx) - alpha1(Lidx)) - ...
           (k1(Lidx)./aL(Lidx).^2) .* log(cos(aL(Lidx).*(alpha(Lidx) - alpha1(Lidx))));

Es(Midx) = 0.5 * K1(Midx) .* theta(Midx).^2 + Utri(Midx);

Es(Ridx) = U2(Ridx) + M2(Ridx).*(alpha(Ridx) - alpha2(Ridx)) - ...
           (k2(Ridx)./aR(Ridx).^2) .* log(cos(aR(Ridx).*(alpha(Ridx) - alpha2(Ridx))));
end

function [Utri, Mtri, ktri] = smoothMagneticEnergyBranch(theta, period, alpha3, K2, epsSmooth)
phase = mod(abs(theta), period);
xi0 = phase ./ epsSmooth;
xi1 = (phase - alpha3) ./ epsSmooth;
xi2 = (phase - period) ./ epsSmooth;
c0 = logCosh(zeros(size(phase))) - logCosh(-alpha3 ./ epsSmooth) + ...
     logCosh(-period ./ epsSmooth);
Utri = K2 .* epsSmooth .* (logCosh(xi0) - logCosh(xi1) + logCosh(xi2) - c0);
Mtri = sign(theta) .* K2 .* (tanh(xi0) - tanh(xi1) + tanh(xi2));
ktri = (K2 ./ epsSmooth) .* (sech(xi0).^2 - sech(xi1).^2 + sech(xi2).^2);
end

function y = logCosh(x)
y = abs(x) + log1p(exp(-2*abs(x))) - log(2);
end
