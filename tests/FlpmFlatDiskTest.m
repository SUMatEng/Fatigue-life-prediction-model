classdef FlpmFlatDiskTest < matlab.unittest.TestCase
    %FLPMFLATDISKTEST  The two corrections from the flat-disk FE check:
    %   crack extension counted as the advance of the front, and the K
    %   factor of irregular voids.

    properties
        mat
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.mat = flpm.material('Ti64-AB');
        end
    end

    methods (Test)
        function extensionIsFrontAdvance(tc)
            % a growing internal disc: extension = increase of the radius,
            % (a - a0)/sqrt(pi), not the increase of sqrt(area)
            a0 = 0.08;
            set = flpm.defectSet(a0, 2, 0);
            r = flpm.fatigueStrength(set, tc.mat);
            out = flpm.fatigueLife(1.3 * r.stress, set, tc.mat);
            tc.verifyGreaterThan(out.final.size, 1.5 * a0);
            tc.verifyEqual(out.final.extension, (out.final.size - a0) / sqrt(pi), 'RelTol', 1e-9);
        end

        function extensionOfAnEllipse(tc)
            % aspect 3: both semi-axes grow by the extension
            a0 = 0.08; ar = 3;
            set = flpm.defectSet(a0, 2, 0, 'Aspect', ar);
            r = flpm.fatigueStrength(set, tc.mat);
            out = flpm.fatigueLife(1.3 * r.stress, set, tc.mat);
            b0 = a0 / sqrt(pi * ar); c0 = ar * b0; e = out.final.extension;
            tc.verifyEqual(pi * (b0 + e) * (c0 + e), out.final.size^2, 'RelTol', 1e-9);
        end

        function kFactorScalesTheStrength(tc)
            % K is linear in the stress: a factor f on K divides the onset
            % stress by f; the limit lies between 1/f and 1 because the
            % factor decays while the threshold builds up
            k = flpm.internal.constants();
            d0 = flpm.defectSet(0.08, 2, 0);
            d1 = flpm.defectSet(0.08, 2, 0, 'KFactor', 1.10);
            s1 = flpm.fatigueStrength(d0, tc.mat);
            s2 = flpm.fatigueStrength(d1, tc.mat);
            tc.verifyGreaterThanOrEqual(s2.stress, s1.stress / 1.10 * (1 - 2e-3));
            tc.verifyLessThan(s2.stress, s1.stress);
            S = flpm.internal.prepareState(d1);
            Y0 = flpm.internal.stressIntensity(flpm.internal.prepareState(d0));
            tc.verifyEqual(flpm.internal.stressIntensity(S), 1.10 * Y0, 'RelTol', 1e-12);
            tc.verifyError(@() flpm.fatigueLife(100, struct('size', 0.08, 'depth', 2, ...
                'position', 0, 'kfactor', -1), tc.mat), 'flpm:defects:kfactor');
        end

        function irregularFactorDecaysWithGrowth(tc)
            % f(e) = 1 + (f - 1)(1 - e/L), L = max(0.3, 2 (f - 1.05)),
            % e = relative growth of sqrt(area); 1 beyond L
            f0 = [1.10; 1.25; 1.38];            % S = 0.95, unknown, 0.67
            L = [0.3; 0.4; 0.66];
            d = flpm.defectSet(0.08 * ones(3, 1), 2, [0; 5; 10], 'KFactor', f0);
            S = flpm.internal.prepareState(d);
            Y0 = flpm.internal.stressIntensity(S) ./ f0;
            for e = [0 0.15 0.3 0.5 0.7]
                T = S; T.a = S.a0 * (1 + e);
                ref = 1 + (f0 - 1) .* max(1 - e ./ L, 0);
                tc.verifyEqual(flpm.internal.stressIntensity(T) ./ Y0, ref, 'RelTol', 1e-12);
            end
        end

        function smoothBluntVoid(tc)
            % A crack growing out of a smooth void starts in its notch
            % field: K/K_rule = [1 + (es/e)^p]^(-1/(2p)), es = 0.385/Kt^2
            % (FE of 32 smooth voids). Crack-like voids keep the rule.
            tc.verifyEqual(flpm.internal.bluntKt([0.25 0.5 1 2]), ...
                [5.4965 3.3034 2.18 1.6045], 'AbsTol', 1e-4);
            tc.verifyTrue(isinf(flpm.internal.bluntKt(NaN)));
            f = flpm.internal.bluntFactor([0.01 0.1 0.5 5], 2.18);
            tc.verifyEqual(f, [0.348698 0.859081 0.988071 0.999775], 'AbsTol', 1e-6);
            tc.verifyEqual(flpm.internal.bluntFactor(0.01, Inf), 1);
            % short-crack limit: K proportional to sqrt(e)
            g = flpm.internal.bluntFactor([1e-4 4e-4], 2.18);
            tc.verifyEqual(g(2) / g(1), 2, 'RelTol', 1e-3);
            % single-defect limit (Octave reference, 3 Dec 2026): the
            % change is small for pores of the size found in scans and
            % large for big round pores
            mat = flpm.material('AlSi10Mg-AB', 'dKth_lc', 1.26);   % Octave reference values computed with the earlier 1.26
            s = @(a, varargin) flpm.fatigueStrength(flpm.defectSet(a, 3, 0, varargin{:}), mat).stress;
            tc.verifyEqual(s(0.18008), 93.576512, 'RelTol', 1e-6);
            tc.verifyEqual(s(0.18008, 'Kt', Inf), 93.576512, 'RelTol', 1e-6);
            tc.verifyEqual(s(0.18008, 'Kt', 2.18), 96.232828, 'RelTol', 1e-6);
            tc.verifyEqual(s(0.8, 'Kt', 2.18), 59.177016, 'RelTol', 1e-6);
            tc.verifyEqual(s(0.8, 'Kt', 1.6), 74.681059, 'RelTol', 1e-6);
            % a linked crack is crack-like; valleys keep their own rule
            S = flpm.internal.prepareState(flpm.defectSet([0.1 0.1], [3 0.01], [0 5], ...
                'Kt', 2.18, 'Shielding', [NaN 1]));
            tc.verifyEqual(S.kt(1), 2.18);
            tc.verifyTrue(isinf(S.kt(2)));
            tc.verifyError(@() flpm.internal.prepareState(flpm.defectSet(0.1, 3, 0, 'Kt', 0.5)), ...
                'flpm:defects:kt');
        end

        function breakThroughRaisesY(tc)
            % a sub-surface pore that has grown through its ligament has
            % Y = 0.72; a defect open to the surface from the start 0.65
            k = flpm.internal.constants();
            tc.verifyEqual(k.Ybreak, 0.72);
            r = 0.05 / sqrt(pi);
            d = flpm.defectSet([0.05; 0.05], [1.3 * r; 0.5 * r], [0; 5]);
            S = flpm.internal.prepareState(d);
            tc.verifyEqual(S.sub0, [true; false]);
            [Y, ~, cls] = flpm.internal.stressIntensity(S);
            tc.verifyEqual(cls, [0; 2]);
            tc.verifyEqual(Y, [k.Yinternal; k.Ysurface], 'RelTol', 1e-12);
            T = S; T.a = 1.5 * S.a;             % both now break the surface
            [Y, ~, cls] = flpm.internal.stressIntensity(T);
            tc.verifyEqual(cls, [2; 2]);
            tc.verifyEqual(Y, [k.Ybreak; k.Ysurface], 'RelTol', 1e-12);
        end

        function kFactorInPopulations(tc)
            k = flpm.internal.constants();
            tc.verifyEqual(k.Kirregular, 1.25);
            args = {'Size', makedist('Lognormal', 'mu', log(0.05), 'sigma', 0.25), ...
                'Depth', makedist('Uniform', 'lower', 0.2, 'upper', 3), 'Count', 20};
            p0 = flpm.defectPopulation('volumetric', args{:});
            p1 = flpm.defectPopulation('volumetric', args{:}, 'KFactor', k.Kirregular);
            tc.verifyEqual(p0.kFactor, 1);
            s0 = flpm.samplePopulation(p0, 'simulation', 1, 'SurfaceLength', 20);
            s1 = flpm.samplePopulation(p1, 'simulation', 1, 'SurfaceLength', 20);
            tc.verifyFalse(isfield(s0, 'kfactor'));
            tc.verifyEqual(s1.kfactor, 1.25 * ones(size(s1.size)));
            % closed form: the whole strength distribution moves by 1/f
            W0 = flpm.weakestLink(p0, tc.mat, 'SurfaceLength', 20);
            W1 = flpm.weakestLink(p1, tc.mat, 'SurfaceLength', 20, 'Map', W0.map);
            tc.verifyEqual(W1.median, W0.median / 1.25, 'RelTol', 1e-9);
        end

        function irregularPoresFromXCT(tc)
            rs = RandStream('mrg32k3a', 'Seed', 3);
            n = 60;
            rho = 3.4 * sqrt(rand(rs, n, 1)); th = 2 * pi * rand(rs, n, 1);
            T = table(rho .* cos(th), rho .* sin(th), 5 * rand(rs, n, 1), ...
                0.02 + 0.02 * rand(rs, n, 1), 'VariableNames', {'x', 'y', 'z', 'sqrtArea'});
            p0 = flpm.poresFromXCT(T, 7, 'ScanLength', 5, 'Threshold', 0.03);
            p1 = flpm.poresFromXCT(T, 7, 'ScanLength', 5, 'Threshold', 0.03, 'Irregular', true);
            tc.verifyEqual(p0.kFactor, 1);
            tc.verifyFalse(isfield(p0.measured, 'kfactor'));
            tc.verifyEqual(p1.kFactor, 1.25);
            tc.verifyEqual(p1.measured.kfactor, 1.25 * ones(size(p1.measured.size)));
            p2 = flpm.poresFromXCT(T, 7, 'ScanLength', 5, 'Threshold', 0.03, ...
                'Irregular', true, 'Solidity', 0.85);
            tc.verifyEqual(p2.kFactor, 1.20, 'AbsTol', 1e-12);
        end

        function irregularFactorFollowsSolidity(tc)
            % FE of 47 voids (Paper 1a): K excess about 1.05 + (1 - S)
            f = flpm.internal.irregularFactor([1 0.95 0.9 0.8 NaN]);
            tc.verifyEqual(f, [1.05 1.10 1.15 1.25 1.25], 'AbsTol', 1e-12);
            tc.verifyEqual(flpm.internal.irregularFactor(), 1.25);
            tc.verifyError(@() flpm.internal.irregularFactor(1.2), 'flpm:irregular:solidity');
        end
    end
end
