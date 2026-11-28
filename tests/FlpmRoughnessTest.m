classdef FlpmRoughnessTest < matlab.unittest.TestCase
    %FLPMROUGHNESSTEST  Profile-based roughness: shielding of valleys and its release.

    properties
        mat
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.mat = flpm.material('Ti64-AB');
        end
    end

    methods (Test)
        function singleAndPeriodicEdgeCracks(tc)
            tc.verifyEqual(flpm.internal.edgeCrackArray(0, 0.03), 1, 'AbsTol', 1e-9);
            % equal cracks at equal pitch: Murakami's periodic surface notches
            for x = [0.1 0.195 0.4]
                a = 0.02; pitch = a / x; m = 31;
                psi = flpm.internal.edgeCrackArray((0:m-1)' * pitch, a * ones(m, 1));
                F = 1.1215 * psi((m + 1) / 2);
                tc.verifyEqual(F, flpm.roughnessShielding(a, pitch), 'RelTol', 0.04);
            end
        end

        function deepValleyIsLessShielded(tc)
            m = 21; pitch = 0.1; d = 0.03 * ones(m, 1);
            p0 = flpm.internal.edgeCrackArray((0:m-1)' * pitch, d);
            d(11) = 0.06;
            p1 = flpm.internal.edgeCrackArray((0:m-1)' * pitch, d);
            tc.verifyGreaterThan(p1(11), p0(11) + 0.1);   % the deep one
            tc.verifyLessThan(p1(12), p0(12) - 0.1);      % its neighbour
            tc.verifyLessThanOrEqual(max(p1), 1 + 1e-6);
        end

        function valleysOfAProfile(tc)
            x = (0:0.0005:4.8)';
            z = 0.02 * cos(2 * pi * x / 0.16);
            V = flpm.profileValleys(x, z, 'Filter', false, 'Threshold', 0.019, 'Extension', 0.03);
            tc.verifyEqual(numel(V.depth), 30, 'AbsTol', 1);
            tc.verifyEqual(V.depth, 0.02 * ones(size(V.depth)), 'AbsTol', 1e-4);
            mid = round(numel(V.F) / 2);
            tc.verifyEqual(V.F(mid), V.Yperiodic, 'RelTol', 0.05);
            % growing out of the valley releases the shielding
            tc.verifyGreaterThan(V.Fext(mid), V.F(mid));
            tc.verifyGreaterThan(V.release(mid), 0);
            tc.verifyEqual(V.sqrtArea(mid), (V.F(mid) / 0.65)^2 * V.depth(mid), 'RelTol', 1e-12);
        end

        function valleyInTheModel(tc)
            % K = F s sqrt(pi d) at the start, whatever the release
            d = 0.04; F = 0.8;
            v = flpm.defectSet(d * sqrt(pi * 10), 0, 0, 'Aspect', 10, 'Shielding', F, 'Release', 0.05);
            S = flpm.internal.prepareState(v);
            [Y, A] = flpm.internal.stressIntensity(S);
            tc.verifyEqual(Y * sqrt(A), F * sqrt(d / 1000), 'RelTol', 1e-12);
            % released shielding lowers the strength towards the unshielded valley
            fixed = flpm.fatigueStrength(flpm.defectSet(d * sqrt(pi * 10), 0, 0, 'Aspect', 10, 'Shielding', F), tc.mat);
            rel = flpm.fatigueStrength(v, tc.mat);
            bare = flpm.fatigueStrength(flpm.defectSet(d * sqrt(pi * 10), 0, 0, 'Aspect', 10, 'Shielding', 1.1215), tc.mat);
            tc.verifyLessThanOrEqual(rel.stress, fixed.stress + 0.2);
            tc.verifyGreaterThanOrEqual(rel.stress, bare.stress - 0.2);
            tc.verifyGreaterThan(fixed.stress, bare.stress);
        end

        function valleysDoNotInteractTwice(tc)
            v = flpm.defectSet(0.04 * sqrt(pi * 10) * [1 1], 0, [0 0.3], 'Axial', [0 0.05], ...
                'Aspect', 10, 'Shielding', 0.9);
            g = flpm.internal.interactionFactor(flpm.internal.prepareState(v));
            tc.verifyEqual(g, [1; 1]);
            % a pore below a valley still interacts with it
            v = flpm.defectSet([0.04 * sqrt(pi * 10), 0.05], [0 0.09], 0, ...
                'Aspect', [10 1], 'Shielding', [0.9 NaN]);
            g = flpm.internal.interactionFactor(flpm.internal.prepareState(v));
            tc.verifyNotEqual(g(2), 1);
        end

        function populationFromProfiles(tc)
            rs = RandStream('mrg32k3a', 'Seed', 4);
            x = (0:0.0005:4.8)';
            z = zeros(size(x));
            for k = 1:40
                z = z + 0.004 * rand(rs) * cos(2 * pi * x / (0.08 + 0.3 * rand(rs)) + 2 * pi * rand(rs));
            end
            V = flpm.profileValleys(x, z, 'Filter', false);
            pop = flpm.roughnessPopulation(V);
            tc.verifyGreaterThan(pop.countPerArea, 0);
            tc.verifyEqual(numel(pop.shielding), pop.fit.nExceedances);
            tc.verifyLessThanOrEqual(max(pop.shielding), 1.1215 + 1e-6);
            s = flpm.samplePopulation(pop, 'simulation', 1, 'SurfaceLength', 20, 'AxialLength', 5);
            tc.verifyTrue(all(ismember(s.shielding, pop.shielding)));
            tc.verifyEqual(s.aspect, 10 * ones(size(s.size)));
            r = flpm.fatigueStrength(s, tc.mat);
            tc.verifyTrue(r.converged);
            W = flpm.weakestLink(pop, tc.mat, 'SurfaceLength', 20, 'AxialLength', 5);
            tc.verifyEqual(W.median, r.stress, 'RelTol', 0.25);
        end
    end
end
