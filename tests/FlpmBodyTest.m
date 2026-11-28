classdef FlpmBodyTest < matlab.unittest.TestCase
    %FLPMBODYTEST  3D body: round bar, stress field, net section, 3D view.

    properties
        mat
        set
    end

    methods (TestMethodSetup)
        function setup(tc)
            tc.mat = flpm.material('Ti64-AB');
            tc.set = flpm.defectSet([0.06 0.05], [0.10 0.60], [0 3], 'Axial', [1 4]);
        end
    end

    methods (Test)
        function coordinatesRoundTrip(tc)
            B = flpm.body('roundBar', 'Diameter', 7, 'GaugeLength', 10);
            x = [3.2 -1 0.5]; y = [0.4 2 -3.1]; z = [1 5 9];
            s = B.fromCartesian(x, y, z, [0.05 0.06 0.07]);
            [x2, y2, z2] = B.toCartesian(s.depth, s.position, s.axial);
            tc.verifyEqual([x2 y2 z2], [x(:) y(:) z(:)], 'AbsTol', 1e-12);
            tc.verifyEqual(s.depth, 3.5 - hypot(x(:), y(:)), 'AbsTol', 1e-12);
            tc.verifyError(@() B.fromCartesian(10, 0, 0, 0.05), 'flpm:body:outside');
        end

        function axialBarEqualsHalfSpace(tc)
            % under uniform stress the body ends the calculation and adds a
            % finite-section correction that is negligible at arrest
            B = flpm.body('roundBar', 'Diameter', 7, 'GaugeLength', 10);
            a = flpm.fatigueStrength(tc.set, tc.mat);
            b = flpm.fatigueStrength(tc.set, tc.mat, flpm.options('Body', B));
            tc.verifyEqual(b.stress, a.stress, 'RelTol', 0.01);
            tc.verifyLessThanOrEqual(b.stress, a.stress + 0.2);
        end

        function bendingScalesWithLocalStress(tc)
            % one defect at theta = 0: strength = uniform strength / f, with
            % f between the stress at the centre and at the front nearest
            % the surface of the arrested crack
            R = 3.5;
            d = flpm.defectSet(0.06, 0.5, 0);
            B = flpm.body('roundBar', 'Diameter', 2 * R, 'Loading', 'bending');
            a = flpm.fatigueStrength(d, tc.mat);
            b = flpm.fatigueStrength(d, tc.mat, flpm.options('Body', B));
            r0 = 0.06 / sqrt(pi);
            tc.verifyLessThan(b.stress, a.stress / (1 - 0.5 / R));
            tc.verifyEqual(b.stress, a.stress / (1 - (0.5 - 2/3 * r0) / R), 'RelTol', 0.015);
            % the same defect on the compression side never grows
            dC = flpm.defectSet(0.06, 0.5, pi * R);
            r = flpm.fatigueLife(600, dC, tc.mat, flpm.options('Body', B));
            tc.verifyEqual(r.N, Inf);
        end

        function rotatingBendingIgnoresAngle(tc)
            R = 3.5;
            B = flpm.body('roundBar', 'Diameter', 2 * R, 'Loading', 'rotatingBending');
            o = flpm.options('Body', B, 'LoadRatio', -1);
            a = flpm.fatigueStrength(flpm.defectSet(0.06, 0.5, 0), tc.mat, o);
            b = flpm.fatigueStrength(flpm.defectSet(0.06, 0.5, 4), tc.mat, o);
            tc.verifyEqual(a.stress, b.stress, 'RelTol', 1e-9);
        end

        function netSectionEndsTheLife(tc)
            % a thin bar fails with a crack smaller than the section and
            % earlier than the half-space: by K_IC with the finite-section
            % correction, by net section if the flow stress is low
            B = flpm.body('roundBar', 'Diameter', 1.2);
            d = flpm.defectSet(0.08, 0.12, 0);
            r = flpm.fatigueLife(500, d, tc.mat, flpm.options('Body', B));
            tc.verifyTrue(any(strcmp(r.status, {'Kc', 'netSection'})));
            tc.verifyLessThan(max(r.final.size)^2, B.sectionArea);
            h = flpm.fatigueLife(500, d, tc.mat);
            tc.verifyLessThan(r.N, h.N);
            soft = tc.mat;
            soft.sigma0 = 620;
            r = flpm.fatigueLife(500, d, soft, flpm.options('Body', B));
            tc.verifyEqual(r.status, 'netSection');
            tc.verifyLessThan(max(r.final.size)^2, B.sectionArea);
        end

        function weakestLinkUsesTheBody(tc)
            pop = flpm.defectPopulation('volumetric', ...
                'Size', makedist('Lognormal', 'mu', log(0.05), 'sigma', 0.25), ...
                'Depth', makedist('Uniform', 'lower', 0.03, 'upper', 3), 'CountPerLength', 3);
            Ba = flpm.body('roundBar', 'Diameter', 7, 'GaugeLength', 10);
            Bb = flpm.body('roundBar', 'Diameter', 7, 'GaugeLength', 10, 'Loading', 'bending');
            Wa = flpm.weakestLink(pop, tc.mat, 'Options', flpm.options('Body', Ba));
            Wb = flpm.weakestLink(pop, tc.mat, 'Options', flpm.options('Body', Bb), 'Map', Wa.map);
            tc.verifyGreaterThan(Wb.median, Wa.median);   % less material at high stress
        end

        function plotBodyDraws(tc)
            B = flpm.body('roundBar', 'Diameter', 3, 'GaugeLength', 5);
            d = flpm.defectSet([0.08 0.05 0.06], [0.12 0.6 1.2], [0 2 5], 'Axial', [1 2.5 4]);
            r = flpm.fatigueLife(450, d, tc.mat, flpm.options('Body', B, 'RecordHistory', true));
            gif = [tempname '.gif'];
            fig = flpm.plotBody(r, B, 'Visible', 'off', 'Animate', gif, 'MaxImages', 6);
            tc.addTeardown(@() close(fig));
            tc.addTeardown(@() delete(gif));
            tc.verifyEqual(numel(findobj(fig, 'Type', 'axes')), 2);
            tc.verifyTrue(isfile(gif));
            fig2 = flpm.plotBody(d, flpm.body('halfSpace'), 'Visible', 'off');
            tc.addTeardown(@() close(fig2));
            tc.verifyEqual(numel(findobj(fig2, 'Type', 'axes')), 2);
        end
    end
end
