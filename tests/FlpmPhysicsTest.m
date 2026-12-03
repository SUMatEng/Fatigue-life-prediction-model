classdef FlpmPhysicsTest < matlab.unittest.TestCase
    %FLPMPHYSICSTEST  Unit tests of the constitutive pieces of the model.
    %   Run with:  results = runtests('tests');

    methods (Test)
        function newmanClosureRatio(tc)
            U = flpm.internal.newmanU(0.1, 2.73);
            tc.verifyEqual(U, 0.782309004496420, 'AbsTol', 1e-12);
            tc.verifyLessThanOrEqual(flpm.internal.newmanU(0.7, 2.73), 1);
        end

        function murakamiInternalAndSurface(tc)
            a = 0.05e-3;  r = a/sqrt(pi);
            S = state([a a a], [1e-3, r, 0]);            % deep, touching, centred
            [Y, A, cls] = flpm.internal.stressIntensity(S);
            tc.verifyEqual(cls(:).', [0 2 2]);
            tc.verifyEqual(Y(:).', [0.5 0.65 0.65]);
            tc.verifyEqual(A(1), a, 'RelTol', 1e-12);
            tc.verifyEqual(A(2), a, 'RelTol', 1e-12);        % whole disc below
            tc.verifyEqual(A(3), a/sqrt(2), 'RelTol', 1e-12); % half disc
        end

        function subSurfacePoreStaysInternal(tc)
            % a pore with an intact ligament is an internal defect, however
            % thin the ligament; the free surface raises its K instead
            a = 0.05e-3;  r = a/sqrt(pi);
            S = state([a a a], [1.01*r, 1.5*r, 3*r], [0 1e-2 2e-2]);   % far apart
            [Y, A, cls] = flpm.internal.stressIntensity(S);
            tc.verifyEqual(cls(:).', [0 0 0]);
            tc.verifyEqual(Y(:).', [0.5 0.5 0.5]);
            tc.verifyEqual(A(:).', [a a a], 'RelTol', 1e-12);
            g = flpm.internal.interactionFactor(S);
            tc.verifyTrue(all(diff(g) < 0) && g(3) > 1 && g(3) < 1.01);
            % FE of a disc below a flat surface, ligament 0.1, 0.2, 0.5, 1.25 r
            F = flpm.internal.surfaceFactor([0.1 0.2 0.5 1.25], [1 1 1 1], [1 1 1 1]);
            tc.verifyEqual(F, [1.271 1.153 1.053 1.013], 'RelTol', 0.01);
            % elongated 2:1 along the surface and normal to it, ligament 0.2
            F = flpm.internal.surfaceFactor([0.2 0.2], [2 1], [1 2]);
            tc.verifyEqual(F, [1.263 1.122], 'RelTol', 0.04);
            % a crack that breaks the surface has no such factor
            tc.verifyEqual(flpm.internal.surfaceFactor([0 -0.3], [1 1], [1 1]), [1 1]);
        end

        function surfaceAreaDecreasesAsCentreRises(tc)
            a = 0.05e-3; r = a/sqrt(pi);
            z = linspace(r, 0, 20);
            [~, A] = flpm.internal.stressIntensity(state(a*ones(1,20), z));
            tc.verifyTrue(all(diff(A) < 0));
        end

        function noSpecimenDimension(tc)
            % lateral translation of the whole set leaves the life unchanged
            mat = flpm.material('Ti64-AB');
            d1 = flpm.defectSet([0.06 0.05], [0.2 0.25], [0 0.12]);
            d2 = flpm.defectSet([0.06 0.05], [0.2 0.25], [0 0.12] + 1234.5);
            r1 = flpm.fatigueLife(300, d1, mat);
            r2 = flpm.fatigueLife(300, d2, mat);
            tc.verifyEqual(r2.N, r1.N, 'RelTol', 1e-12);
        end

        function roughnessShieldingFactor(tc)
            [YR, sa] = flpm.roughnessShielding(0.010, 0.100);
            tc.verifyEqual(YR, 1.032170528546519, 'AbsTol', 1e-12);
            tc.verifyEqual(sa, 0.1*(2.97*0.1 - 3.51*0.01 - 9.74*0.001), 'AbsTol', 1e-15);
            [~, sa2] = flpm.roughnessShielding(0.05, 0.1);
            tc.verifyEqual(sa2, 0.038, 'AbsTol', 1e-15);
            tc.verifySize(flpm.roughnessShielding([0.01 0.02 0.05], 0.1), [1 3]);
        end

        function linkUpAndRecharacterisation(tc)
            % overlapping coplanar flaws link up into the convex hull of
            % the two, with the envelope factor on Y
            a1 = 0.06e-3; a2 = 0.04e-3; r1 = a1/sqrt(pi); r2 = a2/sqrt(pi);
            d = r1 + r2 - 0.1*r2;
            S = state([a1 a2], [0.5e-3 0.5e-3], [0, d]);
            S.ext = [2e-6; 5e-6];  S.dK = [2; 1];
            [M, merged] = flpm.internal.coalesce(S);
            tc.verifyTrue(merged);
            be = asin((r1 - r2)/d);                      % hull of two circles
            hull = (r1 + r2)*d*cos(be) + r1^2*(pi/2 + be) + r2^2*(pi/2 - be);
            tc.verifyEqual(M.a, sqrt(hull), 'RelTol', 1e-3);
            c = (2*r1 + 2*r2 - 0.1*r2)/2;
            tc.verifyEqual(M.s, -r1 + c, 'RelTol', 1e-12);
            tc.verifyEqual(M.ar0, c/r1, 'RelTol', 1e-12);
            tc.verifyEqual(M.ext, 5e-6);
            tc.verifyEqual(M.id, 1);
            Y = flpm.internal.stressIntensity(M);
            tc.verifyEqual(Y, 0.5 * 1.07, 'RelTol', 1e-12);
            % a gap, however small, is interaction, not link-up
            S = state([a1 a2], [0.5e-3 0.5e-3], [0, r1 + r2 + 0.05*r2]);
            [~, merged] = flpm.internal.coalesce(S);
            tc.verifyFalse(merged);
        end

        function mergedDefectMatchesFE(tc)
            % FE of the hull of two touching unit discs: K = 1.570 sigma
            % (unit stress); of a disc and one of half its size: 1.381
            S = state(sqrt(pi)*[1 1], [50 50], [0 2]);
            M = flpm.internal.coalesce(S);
            [Y, A] = flpm.internal.stressIntensity(M);
            tc.verifyEqual(Y*sqrt(pi*A), 1.570, 'RelTol', 0.02);
            S = state(sqrt(pi)*[1 0.5], [50 50], [0 1.5]);
            M = flpm.internal.coalesce(S);
            [Y, A] = flpm.internal.stressIntensity(M);
            tc.verifyEqual(Y*sqrt(pi*A), 1.381, 'RelTol', 0.02);
        end

        function linkUpNeedsAlignedPlanesAndGrowth(tc)
            % pores whose projections overlap on different planes are two
            % defects until a crack grows from one of them (start check)
            a = 0.05e-3; r = a/sqrt(pi);
            S = state([a a], [0.5e-3 0.5e-3], [0 1.5*r]);
            S.y = [0; 1.9*r];                    % H <= 0.5 (l1 + l2)
            [~, merged] = flpm.internal.coalesce(S);
            tc.verifyFalse(merged);
            S.ext = [0; 1e-9];
            [M, merged] = flpm.internal.coalesce(S);
            tc.verifyTrue(merged);
            tc.verifyEqual(M.y, 0.95*r, 'RelTol', 1e-12);
            S.y = [0; 2.1*r];
            [~, merged] = flpm.internal.coalesce(S);
            tc.verifyFalse(merged);
        end

        function coalescenceIsTransitive(tc)
            a = 0.05e-3; r = a/sqrt(pi); d = 1.9*r;    % 1-2, 2-3 overlap; 1-3 not
            S = state([a a a], [1e-3 1e-3 1e-3], [0 d 2*d]);
            S.dK = [1; 3; 2];
            M = flpm.internal.coalesce(S);
            tc.verifyNumElements(M.a, 1);
            tc.verifyEqual(M.id, 2);
            tc.verifyEqual(M.a, sqrt(pi*r^2 + 2*r*2*d), 'RelTol', 1e-3);
        end

        function pennyCrackStressField(tc)
            ps = @flpm.internal.pennyStress;
            tc.verifyEqual(ps([0 0.5 0.9], [0 0 0]), [-1 -1 -1], 'AbsTol', 1e-12);
            rho = [1.2 2 5];
            tc.verifyEqual(ps(rho, 0*rho), (2/pi)*(1./sqrt(rho.^2 - 1) - asin(1./rho)), 'RelTol', 1e-10);
            z = [0.3 1 3];                         % on the axis (closed form)
            tc.verifyEqual(ps(0*z, z), -(2/pi)*(atan(1./z) - z.*(z.^2 - 1)./(1 + z.^2).^2), 'RelTol', 1e-10);
            % continuity off the plane
            tc.verifyEqual(ps(2, 1e-7), ps(2, 0), 'RelTol', 1e-5);
        end

        function interactionFactorValues(tc)
            r = 1; a = sqrt(pi)*r;
            st = @(s, y) struct('a', [a; a], 's', s(:), 'z', [1e4; 1e4], 'y', y(:));
            g = flpm.internal.interactionFactor(st([0 2.1], [0 0]));
            tc.verifyEqual(g, [1 1]' * 1.296, 'RelTol', 0.01);      % gap 0.1 r (Kachanov & Laures)
            g = flpm.internal.interactionFactor(st([0 2.5], [0 0]));
            tc.verifyEqual(g(1), 1.064, 'RelTol', 0.01);              % gap 0.5 r
            g = flpm.internal.interactionFactor(st([0 0], [0 0.5]));
            tc.verifyEqual(g(1), 0.768, 'RelTol', 0.01);              % coaxial, shielding (Isida)
            g = flpm.internal.interactionFactor(st([0 30], [0 0]));
            tc.verifyEqual(g, [1; 1], 'AbsTol', 1e-9);                % far apart
            % scale invariance
            S = st([0 2.3], [0 0.4]); S2 = S; S2.a = 1e-4*S.a; S2.s = 1e-4*S.s; S2.z = 1e-4*S.z; S2.y = 1e-4*S.y;
            tc.verifyEqual(flpm.internal.interactionFactor(S2), flpm.internal.interactionFactor(S), 'RelTol', 1e-9);
        end

        function newmanVectorised(tc)
            R = [-1 -0.2 0 0.1 0.5 0.8];
            U = flpm.internal.newmanU(R, 2.73);
            for k = 1:numel(R)
                if R(k) > 0, f = 0.2; else, f = 0.3; end
                tc.verifyEqual(U(k), flpm.internal.newmanU(R(k), 2.73, f), 'RelTol', 1e-12);
            end
        end

        function projectedAreaForms(tc)
            r = 0.1;                                       % sphere
            P = pi * r^2 * [1 1 1];
            tc.verifyEqual(flpm.projectedArea('Projections', P, 'Normal', [1 2 3]), sqrt(pi)*r, 'RelTol', 1e-12);
            e = [0.3 0.1 0.05];                            % aligned ellipsoid
            P = pi * [e(2)*e(3), e(1)*e(3), e(1)*e(2)];
            tc.verifyEqual(flpm.projectedArea('Projections', P), sqrt(P(3)), 'RelTol', 1e-12);
            n = [0.3 -0.5 0.8];
            tc.verifyEqual(flpm.projectedArea('Ellipsoid', e, 'Normal', n), ...
                flpm.projectedArea('Projections', P, 'Normal', n), 'RelTol', 1e-12);
            % rotating the ellipsoid and the normal together changes nothing
            Q = expm([0 -0.4 0.2; 0.4 0 -0.7; -0.2 0.7 0]);
            tc.verifyEqual(flpm.projectedArea('Ellipsoid', e, 'Axes', Q, 'Normal', (Q*n')'), ...
                flpm.projectedArea('Ellipsoid', e, 'Normal', n), 'RelTol', 1e-12);
            % long axis along the load: the smallest silhouette
            tc.verifyEqual(flpm.projectedArea('Ellipsoid', e, 'Normal', [1 0 0]), sqrt(pi*e(2)*e(3)), 'RelTol', 1e-12);
        end

        function residualStressShiftsMeanStress(tc)
            mat = flpm.material('Ti64-AB');
            d = flpm.defectSet(0.06, 0.03, 0);             % near-surface pore
            s0 = flpm.fatigueStrength(d, mat, flpm.options()).stress;
            z0 = flpm.fatigueStrength(d, mat, flpm.options('ResidualStress', @(z) 0*z)).stress;
            tc.verifyEqual(z0, s0, 'AbsTol', 0.06);
            sc = flpm.fatigueStrength(d, mat, flpm.options('ResidualStress', @(z) -200 + 0*z)).stress;
            st = flpm.fatigueStrength(d, mat, flpm.options('ResidualStress', @(z) 200 + 0*z)).stress;
            tc.verifyGreaterThan(sc, s0);                  % compression helps
            tc.verifyLessThan(st, s0);                     % tension hurts
        end

        function loadRatioFollowsClosure(tc)
            % R < 0: only the tensile part of the cycle opens a crack
            % without a wake, and dKth,lc scales with Newman's closure
            % ratio. R = 0.1 is the reference and is unchanged.
            mat = flpm.material('AlSi10Mg-AB', 'dKth_lc', 1.26);   % reference values computed before dKth_lc 2.2 (3 Dec 2026)
            d = flpm.defectSet(0.5, 3, 0);                 % large internal defect
            s01 = flpm.fatigueStrength(d, mat, flpm.options('LoadRatio', 0.1));
            sm1 = flpm.fatigueStrength(d, mat, flpm.options('LoadRatio', -1));
            s0  = flpm.fatigueStrength(d, mat, flpm.options('LoadRatio', 0));
            tc.verifyEqual(sm1.onset, 2 * s0.onset, 'RelTol', 1e-9);
            tc.verifyEqual(s01.onset, s0.onset, 'RelTol', 1e-9);
            u = flpm.internal.newmanU(0.1, mat.alpha) / flpm.internal.newmanU(-1, mat.alpha);
            tc.verifyEqual(sm1.stress / s01.stress, u, 'RelTol', 0.03);
            % a threshold measured at R = -1 is not scaled at R = -1. The
            % limit is then not higher (here the check U dK >= dKth,eff
            % governs the arrest, so it is the same)
            m2 = flpm.material('AlSi10Mg-AB', 'Rref', -1, 'dKth_lc', 1.26);
            r = flpm.fatigueStrength(d, m2, flpm.options('LoadRatio', -1));
            tc.verifyLessThanOrEqual(r.stress, sm1.stress + 0.1);
            % Ti64-AN (little change of closure with R): between the
            % long-crack ratio and the onset ratio of 2
            mat = flpm.material('Ti64-AN');
            d = flpm.defectSet(0.1, 3, 0);
            a = flpm.fatigueStrength(d, mat, flpm.options('LoadRatio', 0.1)).stress;
            b = flpm.fatigueStrength(d, mat, flpm.options('LoadRatio', -1)).stress;
            tc.verifyGreaterThan(b / a, 1.35);
            tc.verifyLessThan(b / a, 2);
        end

        function noCoalescenceWhenApart(tc)
            a = 0.05e-3;
            S = state([a a], [1e-3 1e-3], [0 3*a]);
            [M, merged] = flpm.internal.coalesce(S);
            tc.verifyFalse(merged);
            tc.verifyNumElements(M.a, 2);
        end
    end
end

function S = state(a, z, s)
% Solver state (SI) from vectors of sqrt(area), depth and position.
if nargin < 3, s = zeros(size(a)); end
n = numel(a);
S = struct('a', a(:), 'z', z(:), 's', s(:), 'y', zeros(n,1), 'ext', zeros(n,1), ...
    'id', (1:n)', 'dK', zeros(n,1));
end
