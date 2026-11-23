%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Hardik Y. Patil                                                      %
% Email: hardikyp@umich.edu                                                    %
% Date: November 22, 2026                                                      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Verify magnetic period, rest-angle selection, energy, and element response.
%
% Inputs: None.
% Outputs: None. Assertions report failures.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

repoRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repoRoot, 'core'), fullfile(repoRoot, 'solver'), ...
    fullfile(repoRoot, 'structures'), fullfile(repoRoot, 'post'));

p = loadStackedSquares();
s = p.springParams;
s.alphaRest = p.alpha0(1) + deg2rad(1.3);
h = 1e-6;

for useRest = [false, true]
    s.useAlphaRest = useRest;
    rest = p.alpha0(1);
    if useRest
        rest = s.alphaRest;
    end

    [~, m0] = magneticMultistableHinge(p.kT(1), rest, p.alpha0(1), ...
        s.alpha1, s.alpha2, s.delta, s.period, s.epsSmooth, ...
        useRest, s.alphaRest);
    e0 = magneticMultistableHingeEnergy(p.kT(1), rest, p.alpha0(1), ...
        s.alpha1, s.alpha2, s.delta, s.period, s.epsSmooth, ...
        useRest, s.alphaRest);
    assert(abs(m0) < 1e-10 && abs(e0) < 1e-10);

    % Compare neighboring periods on each side after removing the linear term.
    for side = [-1, 1]
        x = rest + side * 0.23 * s.period;
        y = x + side * s.period;
        [kx, mx] = magneticMultistableHinge(p.kT(1), x, p.alpha0(1), ...
            s.alpha1, s.alpha2, s.delta, s.period, s.epsSmooth, ...
            useRest, s.alphaRest);
        [ky, my] = magneticMultistableHinge(p.kT(1), y, p.alpha0(1), ...
            s.alpha1, s.alpha2, s.delta, s.period, s.epsSmooth, ...
            useRest, s.alphaRest);
        assert(abs(kx - ky) < 1e-9);
        assert(abs(my - mx - p.kT(1)/1e4*(y - x)) < 1e-9);
    end

    % Check energy and stiffness derivatives in both guards and the interior.
    angles = [s.alpha1 - 0.05, rest - 0.17, rest + 0.19, ...
              s.alpha2 + 0.05];
    energies = magneticMultistableHingeEnergy(p.kT(1), angles, ...
        p.alpha0(1), s.alpha1, s.alpha2, s.delta, s.period, ...
        s.epsSmooth, useRest, s.alphaRest);
    assert(all(isfinite(energies)));
    for x = angles
        [k, m] = magneticMultistableHinge(p.kT(1), x, p.alpha0(1), ...
            s.alpha1, s.alpha2, s.delta, s.period, s.epsSmooth, ...
            useRest, s.alphaRest);
        [~, mp] = magneticMultistableHinge(p.kT(1), x+h, p.alpha0(1), ...
            s.alpha1, s.alpha2, s.delta, s.period, s.epsSmooth, ...
            useRest, s.alphaRest);
        [~, mm] = magneticMultistableHinge(p.kT(1), x-h, p.alpha0(1), ...
            s.alpha1, s.alpha2, s.delta, s.period, s.epsSmooth, ...
            useRest, s.alphaRest);
        ep = magneticMultistableHingeEnergy(p.kT(1), x+h, p.alpha0(1), ...
            s.alpha1, s.alpha2, s.delta, s.period, s.epsSmooth, ...
            useRest, s.alphaRest);
        em = magneticMultistableHingeEnergy(p.kT(1), x-h, p.alpha0(1), ...
            s.alpha1, s.alpha2, s.delta, s.period, s.epsSmooth, ...
            useRest, s.alphaRest);
        assert(all(isfinite([k, m, ep, em])));
        assert(abs((ep-em)/(2*h) - m) < 1e-5 * max(1, abs(m)));
        assert(abs((mp-mm)/(2*h) - k) < 1e-5 * max(1, abs(k)));
    end

    % Verify the assembled tangent against the derivative of internal force.
    nodes = p.springs(1, :);
    coords = p.coords(nodes, :);
    coords(1, 1) = coords(1, 1) + 0.02;
    for type = ["linear", "enhanced", "magnetic"]
        [K, f] = springStiffness(1:3, p.kT(1), type, coords, ...
            p.alpha0(1), s, 1);
        energy = springEnergy(p.kT(1), springInfo(coords, 1:3), ...
            p.alpha0(1), type, s);
        assert(all(isfinite([K(:); f; energy])));
        if type == "magnetic"
            angle = springInfo(coords, 1:3);
            expected = magneticMultistableHingeEnergy(p.kT(1), angle, ...
                p.alpha0(1), s.alpha1, s.alpha2, s.delta, s.period, ...
                s.epsSmooth, useRest, s.alphaRest);
            assert(abs(energy - expected) < 1e-12);
        end
        for j = 1:6
            plus = coords';
            minus = plus;
            plus(j) = plus(j) + h;
            minus(j) = minus(j) - h;
            [~, fp] = springStiffness(1:3, p.kT(1), type, plus', ...
                p.alpha0(1), s, 1);
            [~, fm] = springStiffness(1:3, p.kT(1), type, minus', ...
                p.alpha0(1), s, 1);
            ep = springEnergy(p.kT(1), springInfo(plus', 1:3), ...
                p.alpha0(1), type, s);
            em = springEnergy(p.kT(1), springInfo(minus', 1:3), ...
                p.alpha0(1), type, s);
            assert(abs((ep-em)/(2*h) - f(j)) < ...
                1e-5 * max(1, abs(f(j))));
            difference = norm((fp-fm)/(2*h) - K(:, j));
            tolerance = 1e-4 * max(1, norm(K(:, j)));
            assert(difference < tolerance, ...
                '%s, useRest=%d, column=%d: %g > %g', ...
                type, useRest, j, difference, tolerance);
        end
    end
end

% Check distinct rest angles through global assembly and spring energy.
p = loadStackedSquares();
p.springParams.alphaRest = p.alpha0 + [0.07; -0.11];
for useRest = [false, true]
    s = p.springParams;
    s.useAlphaRest = useRest;
    axial = zeros(p.nBars, 2);
    [K, force] = globalStiffness(p.coords, p.coords, p.springs, ...
        p.sprType, p.nDof, p.nBars, p.nNodes, p.nSpr, p.A, p.E, ...
        p.L, p.L0, p.theta, p.kT, p.alpha0, s, p.reshapeIdx, ...
        p.mapBars, p.mapSprings, axial, 1);
    [Kbar, ~] = globalStiffness(p.coords, p.coords, p.springs, ...
        p.sprType, p.nDof, p.nBars, p.nNodes, p.nSpr, p.A, p.E, ...
        p.L, p.L0, p.theta, zeros(size(p.kT)), p.alpha0, s, ...
        p.reshapeIdx, p.mapBars, p.mapSprings, axial, 1);
    expectedK = zeros(size(K));
    expectedForce = zeros(size(force, 1), 1);
    energy = springEnergy(p.kT, p.alpha0, p.alpha0, p.sprType, s);
    for el = 1:p.nSpr
        nodes = p.springs(el, :);
        a = (p.coords(nodes(1), :) - p.coords(nodes(2), :))';
        b = (p.coords(nodes(3), :) - p.coords(nodes(2), :))';
        N = [0 -1; 1 0];
        J = gradientAlpha(a, b, N, norm(a), norm(b));
        H = hessianAlpha(a, b, N, norm(a), norm(b));
        [k, m] = magneticMultistableHinge(p.kT(el), p.alpha0(el), ...
            p.alpha0(el), s.alpha1, s.alpha2, s.delta, s.period, ...
            s.epsSmooth, useRest, s.alphaRest(el));
        expectedEnergy = magneticMultistableHingeEnergy(p.kT(el), ...
            p.alpha0(el), p.alpha0(el), s.alpha1, s.alpha2, s.delta, ...
            s.period, s.epsSmooth, useRest, s.alphaRest(el));
        assert(abs(energy(el) - expectedEnergy) < 1e-12);
        map = p.mapSprings(el, :);
        expectedForce(map) = expectedForce(map) + m * J;
        expectedK(map, map) = expectedK(map, map) + k * (J * J') + m * H;
    end
    assert(norm(force(:, 2) - expectedForce) < 1e-10);
    assert(norm(K - Kbar - expectedK, 'fro') < 1e-5);
end

% Check rest-angle selection for linear and enhanced springs.
otherTypes = ["linear"; "enhanced"];
for useRest = [false, true]
    s.useAlphaRest = useRest;
    otherEnergy = springEnergy(p.kT, p.alpha0, p.alpha0, otherTypes, s);
    changed = s;
    changed.alphaRest = s.alphaRest + 0.2;
    changedEnergy = springEnergy(p.kT, p.alpha0, p.alpha0, ...
        otherTypes, changed);
    for el = 1:p.nSpr
        rest = p.alpha0(el);
        if useRest
            rest = s.alphaRest(el);
        end
        if otherTypes(el) == "linear"
            moment = p.kT(el) * (p.alpha0(el) - rest);
            expectedEnergy = 0.5 * p.kT(el) * (p.alpha0(el) - rest)^2;
        else
            [~, moment] = enrichedSpringLaw(p.kT(el), p.alpha0(el), ...
                rest, s.alpha1, s.alpha2, s.delta);
            expectedEnergy = enrichedSpringEnergy(p.kT(el), ...
                p.alpha0(el), rest, s.alpha1, s.alpha2, s.delta);
        end
        nodes = p.springs(el, :);
        a = (p.coords(nodes(1), :) - p.coords(nodes(2), :))';
        b = (p.coords(nodes(3), :) - p.coords(nodes(2), :))';
        J = gradientAlpha(a, b, [0 -1; 1 0], norm(a), norm(b));
        [K, f] = springStiffness(nodes, p.kT(el), otherTypes(el), ...
            p.coords, p.alpha0(el), s, el);
        [changedK, changedF] = springStiffness(nodes, p.kT(el), ...
            otherTypes(el), p.coords, p.alpha0(el), changed, el);
        assert(abs(otherEnergy(el) - expectedEnergy) < 1e-12);
        assert(norm(f - moment * J) < 1e-10);
        if useRest
            assert(abs(otherEnergy(el) - changedEnergy(el)) > 1e-6);
            assert(norm(f - changedF) > 1e-6);
        else
            assert(otherEnergy(el) == changedEnergy(el));
            assert(isequal(K, changedK) && isequal(f, changedF));
        end
    end
end

loaders = {@loadStackedSquares, @loadVertColumn24, @loadVertColumn40};
for i = 1:numel(loaders)
    p = loaders{i}();
    for useRest = [false, true]
        p.springParams.useAlphaRest = useRest;
        p.springParams.alphaRest = p.alpha0 + 1e-5;
        out = solverMGDCM(p, 2, 1e-5);
        assert(out.numSteps == 2 && all(isfinite(out.U(:))));
        energy = springEnergy(out.kT, out.alpha(:, end), out.alpha0, ...
            out.sprType, out.springParams);
        assert(all(isfinite(energy)));
    end
end

% Exercise a mixed-law structure through the solver with both rest modes.
p = loadStackedSquares();
p.sprType = ["linear"; "enhanced"];
p.springParams.alphaRest = p.alpha0 + [1e-5; -1e-5];
for useRest = [false, true]
    p.springParams.useAlphaRest = useRest;
    out = solverMGDCM(p, 2, 1e-5);
    assert(out.numSteps == 2 && all(isfinite(out.U(:))));
    energy = springEnergy(out.kT, out.alpha(:, end), out.alpha0, ...
        out.sprType, out.springParams);
    assert(all(isfinite(energy)));
end

disp('Spring rest-angle checks passed.');
