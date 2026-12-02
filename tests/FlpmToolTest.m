classdef FlpmToolTest < matlab.unittest.TestCase
    %FLPMTOOLTEST  The entry point flpm.fatigueLimit and its input helpers.

    properties
        mat
        pores           % synthetic XCT table of a 7 mm bar, 5 mm scanned
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.mat = flpm.material('Ti64-AB');
            rs = RandStream('mrg32k3a', 'Seed', 3);
            n = 60;
            rho = 3.4 * sqrt(rand(rs, n, 1));          % uniform over the section
            th = 2 * pi * rand(rs, n, 1);
            tc.pores = table(rho .* cos(th), rho .* sin(th), 5 * rand(rs, n, 1), ...
                0.02 + 0.02 * rand(rs, n, 1), 'VariableNames', {'x', 'y', 'z', 'sqrtArea'});
        end
    end

    methods (Test)
        function poreTableToPopulation(tc)
            T = tc.pores;
            pop = flpm.poresFromXCT(T, 7, 'ScanLength', 5, 'Threshold', 0.03);
            tc.verifyEqual(pop.fit.sizeModel, 'exponential');   % too few pores for a splice
            n = nnz(T.sqrtArea > 0.03);
            tc.verifyEqual(pop.fit.nExceedances, n);
            tc.verifyEqual(pop.countPerArea, n / (pi * 7 * 5), 'RelTol', 1e-12);
            tc.verifyEqual(pop.sizeOffset, 0.03);
            tc.verifyEqual(pop.size.value.mu, mean(T.sqrtArea(T.sqrtArea > 0.03)) - 0.03, ...
                'RelTol', 1e-12);
            tc.verifyEqual(numel(pop.measured.size), n);
            tc.verifyEqual(pop.depthBounds, [0 3.5]);
            % sampled depths stay inside the bar
            s = flpm.samplePopulation(pop, 'simulation', 1, 'SurfaceLength', pi * 7, ...
                'AxialLength', 500);
            tc.verifyGreaterThan(numel(s.depth), 10);
            tc.verifyTrue(all(s.depth >= 0 & s.depth <= 3.5));
            tc.verifyTrue(all(s.size > 0.03));
            tc.verifyError(@() flpm.poresFromXCT(T(:, 1:3), 7), 'flpm:poresFromXCT:columns');
            tc.verifyError(@() flpm.poresFromXCT(T, 4), 'flpm:poresFromXCT:outside');
        end

        function periodicSurface(tc)
            pop = flpm.surfaceFromProfiles([0.02 0.16]);
            tc.verifyEqual(pop.shielding, flpm.roughnessShielding(0.02, 0.16));
            tc.verifyEqual(pop.count, 1);                 % one valley per bar, no interaction
            tc.verifyEmpty(pop.countPerArea);
            tc.verifyTrue(pop.fit.periodic);
        end

        function mahrFileIsRead(tc)
            x = (0:0.0005:4.8)';
            z = 0.01 * sin(2 * pi * x / 0.15) + 0.004 * sin(2 * pi * x / 0.037);
            f = [tempname '.txt'];
            fid = fopen(f, 'w');
            fprintf(fid, '[PROFILE_HEADER]\r\nNO_POINTS=%d\r\n[PROFILE_VALUES]\r\n', numel(x));
            fprintf(fid, '%d=%.6f %.6f 0\r\n', [(0:numel(x)-1); x'; z']);
            fclose(fid);
            c = onCleanup(@() delete(f));
            a = flpm.surfaceFromProfiles(f);
            b = flpm.surfaceFromProfiles({[x z]});
            tc.verifyEqual(a.fit.nExceedances, b.fit.nExceedances);
            tc.verifyEqual(a.shielding, b.shielding, 'RelTol', 1e-3);   % file rounds to 1 nm
            tc.verifyFalse(a.fit.periodic);
        end

        function noDefectsGivesMaterialStrength(tc)
            P = flpm.fatigueLimit(tc.mat, 'Diameter', 7, 'GaugeLength', 10);
            tc.verifyEqual(P.range, tc.mat.dSigma_e);
            tc.verifyEqual(P.amplitude, tc.mat.dSigma_e / 2);
            tc.verifyEqual(P.maxStress, tc.mat.dSigma_e / 0.9, 'RelTol', 1e-12);
        end

        function fastMethodPoresOnly(tc)
            P = flpm.fatigueLimit('Ti64-AB', 'Diameter', 7, 'GaugeLength', 5, ...
                'Pores', tc.pores, 'Method', 'fast');
            tc.verifyEqual(P.governing.share, 1, 'AbsTol', 1e-9);
            tc.verifyLessThan(P.range, tc.mat.dSigma_e);
            tc.verifyTrue(issorted(P.quantiles.range));
            tc.verifyEqual(P.quantiles.amplitude, P.quantiles.range / 2);
            % the scanned pores alone, as they are
            tc.verifyTrue(isfield(P, 'scanned'));
            tc.verifyGreaterThan(P.scanned.range, 0);
            tc.verifyLessThan(P.scanned.range, tc.mat.dSigma_e);
            tc.verifyGreaterThan(P.scanned.killerSize, 0.03 - 1e-12);
        end

        function fullMethodEqualsMonteCarlo(tc)
            pop = flpm.poresFromXCT(tc.pores, 7);
            surf = flpm.surfaceFromProfiles([0.02 0.16]);
            P = flpm.fatigueLimit(tc.mat, 'Diameter', 7, 'GaugeLength', 1, ...
                'Pores', pop, 'Surface', surf, 'NumBars', 4, 'Seed', 2, 'UseParallel', false);
            B = flpm.body('roundBar', 'Diameter', 7, 'GaugeLength', 1);
            T = flpm.monteCarlo({pop, surf}, tc.mat, 'Options', flpm.options('Body', B), ...
                'NumSimulations', 4, 'Seed', 2);
            tc.verifyEqual(P.bars.stress, T.stress);
            tc.verifyEqual(P.range, median(T.stress(T.converged)));
            tc.verifyEqual(sum(P.governing.share), 1, 'AbsTol', 1e-12);
            tc.verifyEqual(P.governing.population, ["pores"; "surface"]);
            tc.verifyTrue(isfield(P, 'scanned'));       % a population from a table keeps its scan
            tc.verifyTrue(any(contains(P.notes, 'Rv and RSm')));
        end

        function notesFlagExtrapolation(tc)
            P = flpm.fatigueLimit(tc.mat, 'Diameter', 6, 'GaugeLength', 20, ...
                'Pores', tc.pores, 'ScanDiameter', 7, 'NumBars', 1, 'UseParallel', false);
            tc.verifyTrue(any(contains(P.notes, 'measured in a 7 mm bar')));
            tc.verifyTrue(any(contains(P.notes, 'fitted tail')));
            tc.verifyEqual(P.inputs.populations{1}.depthBounds, [0 3]);
        end
    end
end
