classdef FlpmShapeTest < matlab.unittest.TestCase
    %FLPMSHAPETEST  Aspect ratio, stress over the crack, finite-section correction.

    properties
        mat
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.mat = flpm.material('Ti64-AB');
        end
    end

    methods (Test)
        function irwinShapeFactor(tc)
            % internal ellipse relative to the disc of the same area
            d = flpm.defectSet([0.05 0.05 0.05 0.05], 5, 0, 'Aspect', [1 2 5 10]);
            Y = flpm.internal.stressIntensity(flpm.internal.prepareState(d));
            tc.verifyEqual(Y.' / 0.5, [1 1.0907 1.0000 0.8694], 'AbsTol', 2e-4);
            % aspect below 1 is the same ellipse
            d2 = flpm.defectSet(0.05, 5, 0, 'Aspect', 0.5);
            Y2 = flpm.internal.stressIntensity(flpm.internal.prepareState(d2));
            tc.verifyEqual(Y2, Y(2), 'RelTol', 1e-12);
        end

        function tiltDecidesTheLigament(tc)
            % the same sub-surface defect is more severe when it points at
            % the surface (thinner ligament) than lying along it
            d = flpm.defectSet([0.06 0.06], 0.065, [0 5], 'Aspect', 3, 'Tilt', [0 90]);
            S = flpm.internal.prepareState(d);
            [~, ~, cls] = flpm.internal.stressIntensity(S);
            tc.verifyEqual(cls.', [0 0]);
            g = flpm.internal.interactionFactor(S);
            tc.verifyGreaterThan(g(2), g(1));
            a = flpm.fatigueStrength(flpm.defectSet(0.06, 0.065, 0, 'Aspect', 3, 'Tilt', 0), tc.mat);
            b = flpm.fatigueStrength(flpm.defectSet(0.06, 0.065, 0, 'Aspect', 3, 'Tilt', 90), tc.mat);
            tc.verifyLessThan(b.stress, a.stress);
        end

        function discIsUnchanged(tc)
            a = flpm.fatigueStrength(flpm.defectSet(0.06, 0.3, 0), tc.mat);
            b = flpm.fatigueStrength(flpm.defectSet(0.06, 0.3, 0, 'Aspect', 1, 'Tilt', 40), tc.mat);
            tc.verifyEqual(a.stress, b.stress, 'RelTol', 1e-9);
        end

        function crackRoundsAsItGrows(tc)
            d = flpm.defectSet(0.08, 2, 0, 'Aspect', 4);
            r = flpm.fatigueLife(600, d, tc.mat);
            tc.verifyTrue(isfinite(r.N));
            tc.verifyLessThan(r.final.aspect, 1.5);
            tc.verifyGreaterThanOrEqual(r.final.aspect, 1);
        end

        function ellipsesTouchAlongTheirLongAxes(tc)
            a = 0.05e-3; r = a / sqrt(pi);
            S = struct('a', [a; a], 'z', [1e-3; 1e-3], 's', [0; 3 * r], 'y', [0; 0], ...
                'ext', [0; 0], 'id', [1; 2], 'dK', [1; 1]);
            S.a0 = S.a; S.ar0 = [4; 4]; S.tilt = [0; 0];        % c = 2 r each
            [M, merged] = flpm.internal.coalesce(S);
            tc.verifyTrue(merged);
            tc.verifyEqual(M.ar0, (3 * r + 4 * r) / r, 'RelTol', 1e-9);   % 7 r long, r high
            S.tilt = [pi/2; pi/2];                              % b = r/2 each
            [~, merged] = flpm.internal.coalesce(S);
            tc.verifyFalse(merged);
        end

        function stressFollowsTheCrackFront(tc)
            R = 3.5;
            B = flpm.body('roundBar', 'Diameter', 2 * R, 'Loading', 'rotatingBending');
            S = flpm.internal.prepareState(flpm.defectSet(0.2, 1, 0));
            f = flpm.internal.localStress(S, B.stressField);
            r = 0.2 / sqrt(pi);
            tc.verifyEqual(f, 1 - (1 - 2/3 * r) / R, 'RelTol', 1e-12);
            tc.verifyEqual(flpm.internal.localStress(S, []), 1);
        end

        function finiteSectionCorrection(tc)
            D = 8e-3;
            S = flpm.internal.prepareState(flpm.defectSet([0.01 2 * sqrt(pi)], [0 0], 0));
            [Y, ~, ~, fw] = flpm.internal.stressIntensity(S, D);
            tc.verifyEqual(fw(1), 1, 'AbsTol', 2e-3);            % small crack: Murakami
            tc.verifyEqual(fw(2), 1.332, 'AbsTol', 2e-3);        % depth/D = 0.25
            tc.verifyEqual(Y(2), 0.65 * fw(2), 'RelTol', 1e-12);
            % central penny crack, r/R = 0.375 (Benthem-Koiter)
            S = flpm.internal.prepareState(flpm.defectSet(1.5 * sqrt(pi), 4, 0));
            [~, ~, cls, fw] = flpm.internal.stressIntensity(S, D);
            tc.verifyEqual(cls, 0);
            tc.verifyEqual(fw, 1.0320, 'AbsTol', 1e-3);
            % no correction in a half-space
            [~, ~, ~, fw] = flpm.internal.stressIntensity(S);
            tc.verifyEqual(fw, 1);
        end

        function finiteSectionShortensTheLife(tc)
            d = flpm.defectSet(0.08, 0, 0);
            h = flpm.fatigueLife(400, d, tc.mat);
            b = flpm.fatigueLife(400, d, tc.mat, flpm.options('Body', flpm.body('roundBar', 'Diameter', 5)));
            tc.verifyLessThan(b.N, h.N);
        end

        function populationWithAspect(tc)
            pop = flpm.defectPopulation('volumetric', ...
                'Size', makedist('Lognormal', 'mu', log(0.05), 'sigma', 0.2), ...
                'Depth', makedist('Uniform', 'lower', 0.05, 'upper', 3), ...
                'Aspect', makedist('Uniform', 'lower', 1, 'upper', 4), ...
                'Tilt', makedist('Uniform', 'lower', 0, 'upper', 180), 'Count', 40);
            s = flpm.samplePopulation(pop, 'simulation', 1, 'SurfaceLength', 20);
            tc.verifySize(s.aspect, [40 1]);
            tc.verifyGreaterThanOrEqual(min(s.aspect), 1);
            tc.verifyLessThanOrEqual(max(s.aspect), 4);
            r = flpm.fatigueStrength(s, tc.mat);
            tc.verifyTrue(r.converged);
            fig = flpm.plotBody(s, flpm.body('halfSpace'), 'Visible', 'off');
            tc.addTeardown(@() close(fig));
        end
    end
end
