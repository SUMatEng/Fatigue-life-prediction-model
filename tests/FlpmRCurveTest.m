classdef FlpmRCurveTest < matlab.unittest.TestCase
    %FLPMRCURVETEST  Build-up of the threshold with sqrt(Da/l): the strength
    %   of a single defect varies smoothly with its size and follows the
    %   closed-form arrest envelope.

    methods (Test)
        function strengthIsSmoothInDefectSize(tc)
            mat = flpm.material('Ti64-AN');
            a = logspace(log10(0.012), log10(0.3), 12)';         % sqrt(area), mm
            s = zeros(size(a));
            for k = 1:numel(a)
                s(k) = flpm.fatigueStrength(flpm.defectSet(a(k), 3, 0), mat).stress;
            end
            slope = diff(log(s)) ./ diff(log(a));
            tc.verifyTrue(all(slope < 0) && all(slope > -0.5 - 1e-3));
            % no kink: neighbouring slopes differ little (0.2 with exp(-Da/l))
            tc.verifyLessThan(max(abs(diff(slope))), 0.08);
            % arrest governs at every size: strength above growth onset
            on = mat.dKth_eff ./ (0.5 * sqrt(pi * a * 1e-3));
            tc.verifyGreaterThan(s, on);

            % closed form: largest stress at which the crack still arrests
            l = mat.lRcurve * 1e-3;                               % m
            e = [0, logspace(-10, -2, 4000)];                    % front advance, m
            Kth = mat.dKth_eff + (mat.dKth_lc - mat.dKth_eff) * (1 - exp(-sqrt(e / l)));
            ref = zeros(size(a));
            for j = 1:numel(a)
                ref(j) = max(Kth ./ (0.5 * sqrt(pi * (a(j) * 1e-3 + sqrt(pi) * e))));
            end
            % (the plastic-zone term and the finite run-out life are not in it)
            tc.verifyEqual(s, ref, 'RelTol', 0.05);
        end

        function measuredLengthIsUsed(tc)
            % lRcurve sets the build-up length; [] falls back to the
            % difference of the El Haddad lengths (shorter, so stronger)
            d = flpm.defectSet(0.1, 3, 0);
            mat = flpm.material('Ti64-AN');
            sMeas = flpm.fatigueStrength(d, mat).stress;
            sEH = flpm.fatigueStrength(d, flpm.material('Ti64-AN', 'lRcurve', [])).stress;
            sLong = flpm.fatigueStrength(d, flpm.material('Ti64-AN', 'lRcurve', 2 * mat.lRcurve)).stress;
            tc.verifyGreaterThan(sEH, sMeas);
            tc.verifyGreaterThan(sMeas, sLong);
            tc.verifyEqual(mat.lRcurve, 0.45);
            tc.verifyEqual(flpm.material('AlSi10Mg-AB').lRcurve, 0.15);
        end
    end
end
