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
            % K is linear in the stress: a factor f on K divides the limit by f
            s1 = flpm.fatigueStrength(flpm.defectSet(0.08, 2, 0), tc.mat);
            s2 = flpm.fatigueStrength(flpm.defectSet(0.08, 2, 0, 'KFactor', 1.10), tc.mat);
            tc.verifyEqual(s2.stress, s1.stress / 1.10, 'RelTol', 2e-3);
            tc.verifyError(@() flpm.fatigueLife(100, struct('size', 0.08, 'depth', 2, ...
                'position', 0, 'kfactor', -1), tc.mat), 'flpm:defects:kfactor');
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
