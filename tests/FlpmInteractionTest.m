classdef FlpmInteractionTest < matlab.unittest.TestCase
    %FLPMINTERACTIONTEST  Pair, cluster and free-surface interaction, and the
    %   merge rule, against 3D finite-element solutions (docs/MODEL.md).
    %
    %   The FE values are K of a crack with its neighbours divided by K of
    %   the same crack alone on the same mesh (P2 tetrahedra; validated
    %   against Irwin, Kachanov & Laures, Isida and Newman & Raju to about
    %   1 %). Lengths are in units of the radius of the first crack.

    properties (Constant)
        % ax1 by1 | x2 y2 H | ax2 by2 | function (crack 1, 2) | FE (crack 1, 2)
        % semi-axes ax along x, by along y; second crack centred at (x2, y2),
        % its plane H away along the load
        Pairs = [ ...
            1 1    2.2    0      0    1      1       1.1668 1.1668  1.1682 1.1658   % coplanar discs
            1 1    2.1    0      0    1      1       1.3044 1.3044  1.3045 1.3019
            1 1    3.0    0      0    1      1       1.0232 1.0232  1.0250 1.0201
            1 1    0      0      0.5  1      1       0.7691 0.7691  0.7610 0.7610   % stacked discs
            1 1    0      0      1.5  1      1       0.8783 0.8783  0.8838 0.8830
            1 1    1.6    0      0    0.5    0.5     1.1262 1.3621  1.1388 1.3621   % unequal discs
            2 1    4.1    0      0    2      1       1.2612 1.2612  1.2723 1.2690   % ellipses, tip to tip
            2 1    3.05   0      0    1      1       1.5231 1.3963  1.4899 1.4283
            2 1    3.2    0      0    1      2       1.3136 1.1069  1.2901 1.1385
            1 2    1.6    0      0    0.5    1       1.1885 1.5243  1.2256 1.5573   % side by side
            2 1    1.8596 1.8596 0    2      1       1.4135 1.4135  1.4769 1.4725   % diagonal
            1 1    2.2    0      1.5  1      1       1.0113 1.0113  1.0130 1.0121   % offset planes
            1 1    3.3    0      1.5  2      2       1.0599 1.0110  1.0599 1.0129
            1 2    2.3    0      1.0  1      2       1.0777 1.0777  1.0699 1.0698
            1 2    0      0      0.5  1      2       0.7620 0.7620  0.7814 0.7822
            3 1    3.9373 0      0.3  0.4160 0.4160  1.0165 1.0549  1.0059 1.0729   % random pairs
            1 2    2.6005 0      0    0.8089 2.4268  1.0752 1.0645  1.0647 1.0673
            1 1.5  0.6355 0      1.0  0.5204 0.5204  1.0005 1.0000  1.0026 0.8716];   % crack 2 partly outside: no shielding credit (was 0.8817)
    end

    methods (Test)
        function pairFunctionReproducesReference(tc)
            % the MATLAB function against the reference implementation
            % that was fitted to the FE
            P = tc.Pairs;
            for k = 1:size(P, 1)
                [g1, g2] = pairOf(P(k, :), 0);
                tc.verifyEqual([g1 g2], P(k, 8:9), 'AbsTol', 2e-3, sprintf('pair %d', k));
            end
        end

        function pairFunctionMatchesFE(tc)
            P = tc.Pairs;
            e = zeros(size(P, 1), 2);
            for k = 1:size(P, 1)
                [g1, g2] = pairOf(P(k, :), 0);
                e(k, :) = [g1 g2] ./ P(k, 10:11) - 1;
            end
            floored = P(:, 8:9) == 1 & P(:, 10:11) < 1;      % shielding not credited
            tc.verifyLessThan(max(abs(e(~floored))), 0.07);
            tc.verifyLessThan(abs(median(e(~floored))), 0.01);
            tc.verifyGreaterThan(e(floored), 0);             % conservative
        end

        function crossedPairsGetNoShielding(tc)
            % FE (Paper 1a, 2 Dec 2026): a 2:1 crack over a 2:1 crack turned
            % by 90 deg, planes H apart, second crack shifted f*2 along x.
            % FE gives 0.86 to 1.14; Kachanov with effective radii gave
            % 0.75 to 0.81, and 0.007 to 0.32 for the shifted pair.
            E = @(s, b, c, t) struct('s', s, 'z', 0, 'b', b, 'c', c, 'tilt', t);
            for H = [0.2 0.5 1.0]
                for f = [0 0.5]
                    [g1, g2] = flpm.internal.pairInteraction(E(0, 1, 2, 0), E(2 * f, 1, 2, pi/2), H);
                    tc.verifyGreaterThanOrEqual([g1 g2], [1 1]);
                end
            end
            % parallel and stacked: shielding kept (FE 0.72, 0.65)
            [g1, g2] = flpm.internal.pairInteraction(E(0, 1, 2, 0), E(0, 1, 2, 0), 0.2);
            tc.verifyLessThan([g1 g2], [0.8 0.8]);
            % within 20 deg still counts as parallel; 30 deg does not
            g = flpm.internal.pairInteraction(E(0, 1, 2, 0), E(0, 0.5, 1, 15 * pi/180), 0.5);
            tc.verifyLessThan(g, 1);
            g = flpm.internal.pairInteraction(E(0, 1, 2, 0), E(0, 0.5, 1, 30 * pi/180), 0.5);
            tc.verifyEqual(g, 1);
        end

        function pairIsInvariantToRotation(tc)
            % turning the whole pair in its plane changes nothing (this is
            % what exercises the tilt of the ellipses)
            P = tc.Pairs([8 9 11 16], :);
            for k = 1:size(P, 1)
                [a1, a2] = pairOf(P(k, :), 0);
                [b1, b2] = pairOf(P(k, :), 0.7);
                tc.verifyEqual([b1 b2], [a1 a2], 'RelTol', 2e-3);
            end
        end

        function gapIsTheShortestDistance(tc)
            E = @(s, z, b, c, t) struct('s', s, 'z', z, 'b', b, 'c', c, 'tilt', t);
            [~, ~, gap] = flpm.internal.pairInteraction(E(0, 0, 1, 2, 0), E(4.3, 0, 1, 2, 0), 0);
            tc.verifyEqual(gap, 0.3, 'AbsTol', 1e-3);
            [~, ~, gap] = flpm.internal.pairInteraction(E(0, 0, 1, 2, pi/2), E(2.3, 0, 1, 2, pi/2), 0);
            tc.verifyEqual(gap, 0.3, 'AbsTol', 1e-3);
            % overlapping projections: negative
            [~, ~, gap] = flpm.internal.pairInteraction(E(0, 0, 1, 2, 0), E(3, 0, 1, 2, 0), 0.4);
            tc.verifyEqual(gap, -1, 'AbsTol', 1e-9);
        end

        function elongatedPoresDifferFromEqualAreaDiscs(tc)
            % two 2:1 ellipses, same centres: tip to tip they interact, side
            % by side at the same centre distance hardly; equal-area discs
            % cannot tell the two apart
            a = sqrt(pi * 2);
            S = struct('a', [a; a], 's', [0; 4.2], 'z', [1e4; 1e4], 'y', [0; 0], ...
                'a0', [a; a], 'ar0', [2; 2], 'tilt', [0; 0]);
            tip = flpm.internal.interactionFactor(S);
            S.tilt = [pi/2; pi/2];
            side = flpm.internal.interactionFactor(S);
            tc.verifyGreaterThan(tip(1), 1.10);
            tc.verifyLessThan(side(1), 1.03);
        end

        function clustersMatchFE(tc)
            % discs of unit radius; the first is the one examined. Columns
            % x y axial. Pair effects add as angular profiles, not as numbers.
            C = {[0 0 0; 2.2 0 0; -2.2 0 0],                         1.1793   % row of three
                 [0 0 0; 2.2 0 0; 1.1 1.9053 0],                     1.2164   % triangle
                 [0 0 0; 2.2 0 0; -2.2 0 0; 0 2.2 0; 0 -2.2 0],      1.2318   % cross of five
                 [0 0 0; 2.2 0 0; -1.5 0 0.5],                       1.2043   % one on another plane
                 [0 0 0; 2.5 0 0; -2.5 0 0],                         1.0661
                 [0 0 0; 2.5 0 0; 1.25 2.1651 0],                    1.0912
                 [0 0 0; 2.5 0 0; -2.5 0 0; 0 2.5 0; 0 -2.5 0],      1.0970};
            for k = 1:size(C, 1)
                X = C{k, 1};  n = size(X, 1);
                S = struct('a', sqrt(pi) * ones(n, 1), 's', X(:, 1), 'z', 1e4 + X(:, 2), 'y', X(:, 3));
                g = flpm.internal.interactionFactor(S);
                tc.verifyEqual(g(1), C{k, 2}, 'RelTol', 0.03, sprintf('cluster %d', k));
            end
            % the sum of the pair factors would be far too high for the cross
            S = struct('a', sqrt(pi) * [1; 1], 's', [0; 2.2], 'z', [1e4; 1e4], 'y', [0; 0]);
            g2 = flpm.internal.interactionFactor(S);
            tc.verifyGreaterThan(1 + 4 * (g2(1) - 1), 1.6);
        end

        function neighbourAndSurfaceMatchFE(tc)
            % a disc with its ligament to the free surface (0.3 r, 1 r) and
            % a neighbour on the far side (gap 0.2 r, 0.5 r)
            C = [0.3 0.2 1.1894; 1.0 0.2 1.1718; 0.3 0.5 1.1063; 1.0 0.5 1.0660];
            for k = 1:size(C, 1)
                z1 = 1 + C(k, 1);
                S = struct('a', sqrt(pi) * [1; 1], 's', [0; 0], 'z', [z1; z1 + 2 + C(k, 2)], 'y', [0; 0]);
                g = flpm.internal.interactionFactor(S);
                tc.verifyEqual(g(1), C(k, 3), 'RelTol', 0.02);
            end
        end

        function cachedPairTermsGiveTheSameFactor(tc)
            d = flpm.defectSet([0.05 0.04 0.06], [0.05 0.08 0.2], [0 0.07 0.1], 'Axial', [0 0.01 0.03], ...
                'Aspect', [1 2 1.5], 'Tilt', [0 30 80]);
            S = flpm.internal.prepareState(d);
            [g, info] = flpm.internal.interactionFactor(S);
            tc.verifyEqual(flpm.internal.interactionFactor(S, info), g, 'RelTol', 1e-12);
            tc.verifyEqual(info.pairs, 3);
        end
    end

    methods (Test, TestTags = {'Solver'})
        function pairPassesTwoChecks(tc)
            % Two equal coplanar pores. Far apart they are single pores. As
            % the gap closes the strength falls towards that of the two
            % pores merged from the start (the hull, judged against the
            % short-crack threshold), never below it, and reaches it for a
            % very thin ligament. For a slow R-curve (measured build-up
            % length) the merged hull can be weaker than the stress needed
            % to start a crack at one pore of the pair, so at small but
            % finite gaps the start check governs and the strength lies
            % between the two.
            mat = flpm.material('Ti64-AN');
            a = 0.06;  r = a / sqrt(pi);
            one = flpm.fatigueStrength(flpm.defectSet(a, 1, 0), mat).stress;
            gaps = [8 1 0.5 0.2 0.05];
            s = arrayfun(@(g) flpm.fatigueStrength(flpm.defectSet([a a], 1, [0 (2 + g) * r]), mat).stress, gaps);
            touching = flpm.fatigueStrength(flpm.defectSet([a a], 1, [0 2 * r]), mat).stress;
            tc.verifyEqual(s(1), one, 'RelTol', 0.02);
            tc.verifyTrue(all(diff(s(1:3)) < 0));
            tc.verifyLessThan(touching, 0.9 * one);
            tc.verifyTrue(all(diff(s) <= 0.01 * one));
            tc.verifyGreaterThanOrEqual(s(4:5), 0.97 * touching * [1 1]);
            tc.verifyEqual(s(5), touching, 'RelTol', 0.03);
        end

        function subSurfacePorePassesTwoChecks(tc)
            % A pore below the surface: with a thick ligament it is an
            % internal pore; as the ligament thins the strength falls. A
            % crack that breaks through a thin ligament has Y = 0.72
            % (constants, Ybreak), so the strength settles 0.65/0.72 of
            % that of the same pore open to the surface from the start.
            mat = flpm.material('Ti64-AN');
            a = 0.06;  r = a / sqrt(pi);
            lig = [20 1 0.5 0.1 0.02];
            s = arrayfun(@(t) flpm.fatigueStrength(flpm.defectSet(a, (1 + t) * r, 0), mat).stress, lig);
            deep = flpm.fatigueStrength(flpm.defectSet(a, 5, 0), mat).stress;
            open = flpm.fatigueStrength(flpm.defectSet(a, r, 0), mat).stress;
            tc.verifyEqual(s(1), deep, 'RelTol', 0.02);
            tc.verifyTrue(all(diff(s(1:3)) < 0));
            tc.verifyLessThan(open, 0.9 * deep);
            k = flpm.internal.constants();
            tc.verifyEqual(s(4:5), open * k.Ysurface / k.Ybreak * [1 1], 'RelTol', 0.03);
            tc.verifyLessThan(s(4:5), open * [1 1]);
        end

        function stackedPoresLinkOnlyAfterACrackStarts(tc)
            % Two pores whose projections overlap, on planes one radius
            % apart: they shield each other, so a crack starts at a higher
            % stress than from the same two pores in one plane; once it
            % has started they link up. The pair is therefore at least as
            % strong as the coplanar pair, and its onset is higher.
            mat = flpm.material('Ti64-AN');
            a = 0.06;  r = a / sqrt(pi);
            flat = flpm.fatigueStrength(flpm.defectSet([a a], 1, [0 0.5 * r]), mat);
            stack = flpm.fatigueStrength(flpm.defectSet([a a], 1, [0 0.5 * r], 'Axial', [0 r]), mat);
            tc.verifyGreaterThan(stack.onset, flat.onset);
            tc.verifyGreaterThanOrEqual(stack.stress, flat.stress - 0.1);
        end
    end
end

function [g1, g2] = pairOf(p, turn)
% pair factors of one row of Pairs, with the pair turned by 'turn' (rad)
R = [cos(turn) -sin(turn); sin(turn) cos(turn)];
c2 = R * [p(3); p(4)];
E1 = ell(0, 0, p(1), p(2), turn);
E2 = ell(c2(1), c2(2), p(6), p(7), turn);
[g1, g2] = flpm.internal.pairInteraction(E1, E2, p(5));
end

function E = ell(s, z, ax, by, turn)
E = struct('s', s, 'z', z, 'b', min(ax, by), 'c', max(ax, by), 'tilt', turn + (by > ax) * pi / 2);
end
