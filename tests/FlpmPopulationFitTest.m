classdef FlpmPopulationFitTest < matlab.unittest.TestCase
    %FLPMPOPULATIONFITTEST  Pore and valley populations fitted from measurements:
    %   spliced size fit from the median up, bar-to-bar count scatter,
    %   ring/core split, clustering and the bounded surface tail.

    properties
        mat
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.mat = flpm.material('Ti64-AB');
        end
    end

    methods (Test)
        function splicedFitFollowsTheData(tc)
            rs = RandStream('mrg32k3a', 'Seed', 11);
            a = exp(log(0.02) + 0.45 * randn(rs, 4000, 1));
            u = median(a);
            f = flpm.internal.splicedSize(a, u);
            x = sort(a(a > u));
            tc.verifyGreaterThan(f.t, prctile(x, 60) - 1e-12);
            tc.verifyLessThan(f.t, prctile(x, 97) + 1e-12);
            tc.verifyEqual(cdf(f.dist, u), 0, 'AbsTol', 1e-12);
            tc.verifyEqual(cdf(f.dist, f.t), 1 - f.phi, 'AbsTol', 2e-3);
            % close to the empirical distribution everywhere (KS distance)
            Fe = (1:numel(x))' / numel(x);
            tc.verifyLessThan(max(abs(cdf(f.dist, x) - Fe)), 0.03);
            tc.verifyError(@() flpm.internal.splicedSize(a(1:60), median(a(1:60))), ...
                'flpm:splicedSize:few');
        end

        function poresFromTheMedianUp(tc)
            T = tc.bar(1500, 0.02, 0.02, 7);
            pop = flpm.poresFromXCT(T, 7, 'ScanLength', 5, 'Clustering', 'none', 'CountCoV', 0);
            tc.verifyEqual(pop.fit.sizeModel, 'spliced');
            tc.verifyEqual(pop.fit.threshold, median(T.sqrtArea), 'RelTol', 1e-12);
            tc.verifyEqual(pop.fit.nExceedances, nnz(T.sqrtArea > median(T.sqrtArea)));
            s = flpm.samplePopulation(pop, 'simulation', 1, 'SurfaceLength', pi * 7, ...
                'AxialLength', 5);
            tc.verifyTrue(all(s.size > pop.fit.threshold - 1e-12));
            e = flpm.poresFromXCT(T, 7, 'ScanLength', 5, 'SizeModel', 'exponential', ...
                'Clustering', 'none', 'CountCoV', 0);
            tc.verifyEqual(e.fit.threshold, prctile(T.sqrtArea, 75), 'RelTol', 1e-12);
        end

        function countScatterBetweenBars(tc)
            pop = flpm.defectPopulation('volumetric', 'Size', 0.05, 'Depth', 1, ...
                'DepthBounds', [0 3.5], 'Count', 20, 'CountModel', 'poisson', 'CountCoV', 0.5);
            n = zeros(3000, 1);
            for k = 1:numel(n)
                s = flpm.samplePopulation(pop, 'simulation', k, 'SurfaceLength', pi * 7);
                n(k) = numel(s.size);
            end
            tc.verifyEqual(mean(n), 20, 'RelTol', 0.05);
            tc.verifyEqual(var(n), 20 + 0.25 * 400, 'RelTol', 0.15);   % mixed Poisson
            tc.verifyError(@() flpm.defectPopulation('volumetric', 'Size', 0.05, 'Depth', 1, ...
                'Count', 20, 'CountCoV', 0.5), 'flpm:population:countCoV');
            % closed form: P_s = (1 + c^2 Lambda)^(-1/c^2)
            opts = flpm.options('Body', flpm.body('roundBar', 'Diameter', 7, 'GaugeLength', 5));
            pv = flpm.defectPopulation('volumetric', 'Size', makedist('Exponential', 'mu', 0.02), ...
                'SizeOffset', 0.03, 'Depth', makedist('Uniform', 'lower', 0, 'upper', 3.5), ...
                'DepthBounds', [0 3.5], 'Count', 20, 'CountModel', 'poisson', 'CountCoV', 0.5);
            W = flpm.weakestLink({pv}, tc.mat, 'Options', opts);
            tc.verifyEqual(W.Pf, 1 - (1 + 0.25 * W.Lambda) .^ (-4), 'AbsTol', 1e-10);
            pv.countCoV = 0;
            W0 = flpm.weakestLink({pv}, tc.mat, 'Options', opts);
            tc.verifyEqual(W0.Pf, 1 - exp(-W0.Lambda), 'AbsTol', 1e-10);
        end

        function ringAndCoreAreSplitWhenTheyDiffer(tc)
            R = 3.5;
            ring = tc.bar(600, 0.015, 0.03, 7, [R - 0.3, R - 0.02]);
            core = tc.bar(1500, 0.015, 0.012, 7, [0, R - 0.4]);
            P = flpm.poresFromXCT([ring; core], 7, 'ScanLength', 5, 'Clustering', 'none');
            tc.verifyTrue(iscell(P));
            tc.verifyEqual(P{1}.depthBounds, [0 0.35], 'AbsTol', 1e-12);
            tc.verifyEqual(P{2}.depthBounds, [0.35 3.5], 'AbsTol', 1e-12);
            tc.verifyEqual(string(P{1}.name), "pores (ring)");
            tc.verifyLessThan(P{1}.fit.zoneTest.p, 0.01);
            % one uniform population is not split
            U = flpm.poresFromXCT(core, 7, 'ScanLength', 5, 'Clustering', 'none');
            tc.verifyTrue(isstruct(U));
            tc.verifyEqual(U.depthBounds, [0 3.5]);
            N = flpm.poresFromXCT([ring; core], 7, 'ScanLength', 5, 'Zones', 'none', ...
                'Clustering', 'none');
            tc.verifyTrue(isstruct(N));
            % the tool takes both zones; a 5 mm bar keeps the ring and cuts the core
            F = flpm.fatigueLimit(tc.mat, 'Diameter', 5, 'GaugeLength', 5, 'Pores', P, ...
                'Method', 'fast');
            tc.verifyEqual(height(F.governing), 2);
            tc.verifyEqual(F.inputs.populations{2}.depthBounds, [0.35 2.5], 'AbsTol', 1e-12);
            tc.verifyTrue(any(contains(F.notes, 'described separately')));
        end

        function clusteredPoresAreDetected(tc)
            rs = RandStream('mrg32k3a', 'Seed', 5);
            np = 60; m = 8;                              % 60 clusters of about 8 pores
            c = [2.5 * sqrt(rand(rs, np, 1)), 2 * pi * rand(rs, np, 1), 8 * rand(rs, np, 1)];
            X = [];
            for k = 1:np
                q = m;
                xy = [c(k, 1) * cos(c(k, 2)), c(k, 1) * sin(c(k, 2))] + 0.08 * randn(rs, q, 2);
                X = [X; xy, c(k, 3) + 0.08 * randn(rs, q, 1)]; %#ok<AGROW>
            end
            X = X(hypot(X(:, 1), X(:, 2)) < 3.4 & X(:, 3) > 0 & X(:, 3) < 8, :);
            a = exp(log(0.02) + 0.4 * randn(rs, size(X, 1), 1));
            T = table(X(:, 1), X(:, 2), X(:, 3), a, 'VariableNames', {'x', 'y', 'z', 'sqrtArea'});
            pop = flpm.poresFromXCT(T, 7, 'ScanLength', 8, 'Threshold', 0, ...
                'SizeModel', 'exponential', 'Zones', 'none');
            tc.verifyNotEmpty(pop.clustering);
            tc.verifyGreaterThan(pop.clustering.meanClusterSize, 2);
            tc.verifyLessThan(pop.clustering.spread(1), 0.3);
        end

        function surfaceTailBothWays(tc)
            rs = RandStream('mrg32k3a', 'Seed', 9);
            p = 0.1; nv = 300;
            d = 0.01 + 0.01 * rand(rs, nv, 1);           % bounded valley depths
            x = (0:0.001:nv * p - 0.001)';
            k = floor(x / p) + 1;
            z = 0.002 - d(k) .* sin(pi * (x - (k - 1) * p) / p) .^ 2;
            P = flpm.fatigueLimit(tc.mat, 'Diameter', 7, 'GaugeLength', 10, ...
                'Surface', {[x z]}, 'Method', 'fast');
            tc.verifyTrue(isfield(P, 'boundedSurface'));
            b = P.boundedSurface;
            tc.verifyGreaterThan(b.maxDepth, 0);
            tc.verifyGreaterThanOrEqual(b.amplitude, P.amplitude - 1e-9);  % lighter tail
            tc.verifyTrue(any(contains(P.notes, 'bounded')));
            Q = flpm.fatigueLimit(tc.mat, 'Diameter', 7, 'GaugeLength', 10, ...
                'Surface', {[x z]}, 'Method', 'fast', 'SurfaceTail', 'exponential');
            tc.verifyFalse(isfield(Q, 'boundedSurface'));
            tc.verifyEqual(Q.amplitude, P.amplitude);
        end
    end

    methods (Static)
        function T = bar(n, lo, mexcess, D, rhoRange)
            % Synthetic pore table: sizes lo + exponential, centres uniform in a ring.
            if nargin < 5, rhoRange = [0, D / 2 - 0.05]; end
            rs = RandStream('mrg32k3a', 'Seed', n + round(1e4 * mexcess));
            r2 = rhoRange .^ 2;
            rho = sqrt(r2(1) + diff(r2) * rand(rs, n, 1));
            th = 2 * pi * rand(rs, n, 1);
            a = lo - mexcess * log(rand(rs, n, 1));
            T = table(rho .* cos(th), rho .* sin(th), 5 * rand(rs, n, 1), a, ...
                'VariableNames', {'x', 'y', 'z', 'sqrtArea'});
        end
    end
end
