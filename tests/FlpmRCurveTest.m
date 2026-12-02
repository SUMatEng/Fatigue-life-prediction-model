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
            % default build-up length: difference of the El Haddad lengths
            l = ((mat.dKth_lc / (0.65 * mat.dSigma_e))^2 ...
                - (mat.dKth_eff / (0.65 * mat.dSigma_e))^2) / pi;   % m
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
            % the default ([]) is the difference of the El Haddad lengths;
            % a given lRcurve replaces it (longer build-up, so weaker)
            d = flpm.defectSet(0.1, 3, 0);
            mat = flpm.material('Ti64-AN');
            tc.verifyEmpty(mat.lRcurve);
            tc.verifyEmpty(flpm.material('AlSi10Mg-AB').lRcurve);
            sEH = flpm.fatigueStrength(d, mat).stress;
            sMeas = flpm.fatigueStrength(d, flpm.material('Ti64-AN', 'lRcurve', 0.45)).stress;
            sLong = flpm.fatigueStrength(d, flpm.material('Ti64-AN', 'lRcurve', 0.90)).stress;
            tc.verifyGreaterThan(sEH, sMeas);
            tc.verifyGreaterThan(sMeas, sLong);
        end
    end
end
