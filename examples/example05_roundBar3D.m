%% Example 5 - A 3D round bar with pores and surface roughness
% The body gives the defects 3D coordinates, a stress field and a finite
% cross-section. Pores and roughness valleys are sampled over the
% circumference and the gauge length and interact in the same set. The
% pores are ellipses of random aspect ratio and orientation; the stress
% is evaluated over each crack and K is corrected for the finite section.

mat = flpm.material('Ti64-AB');
B   = flpm.body('roundBar', 'Diameter', 7.3, 'GaugeLength', 10);     % axial loading
opts = flpm.options('Body', B, 'RecordHistory', true);

YR = flpm.roughnessShielding(0.020, 0.160);                % Rv, RSm in mm
rough = flpm.defectPopulation('surface', ...
    'Size', makedist('Exponential', 'mu', 0.010), 'SizeOffset', 0.020, ...
    'CountPerArea', 0.35, 'ShieldingFactor', YR, 'Name', 'AB surface');
pores = flpm.defectPopulation('volumetric', ...
    'Size',  makedist('Lognormal', 'mu', log(0.060), 'sigma', 0.20), ...
    'Depth', makedist('Gamma', 'a', 2.0, 'b', 0.12), 'DepthBounds', [0 3.6], ...
    'Aspect', makedist('Uniform', 'lower', 1, 'upper', 3), ...     % long/short axis
    'Tilt', makedist('Uniform', 'lower', 0, 'upper', 180), ...     % to the surface, degrees
    'CountPerArea', 0.5, 'Name', 'pores');

% one bar: its defects, its strength, and how it fails just above it
set = flpm.samplePopulation({pores, rough}, 'simulation', 1, ...
    'SurfaceLength', B.surfaceLength, 'AxialLength', B.gaugeLength, 'Seed', 5);
st  = flpm.fatigueStrength(set, mat, flpm.options('Body', B));
r   = flpm.fatigueLife(1.1 * st.stress, set, mat, opts);
fprintf('%d defects; strength %.0f MPa; at 1.1x: %s after %.3g cycles\n', ...
    numel(set.size), st.stress, r.status, r.N);
flpm.plotBody(r, B, 'Animate', 'roundBar3D.gif');

% the same populations in bending (closed form)
Bb = flpm.body('roundBar', 'Diameter', 7.3, 'GaugeLength', 10, 'Loading', 'bending');
Wa = flpm.weakestLink({pores, rough}, mat, 'Options', flpm.options('Body', B));
Wb = flpm.weakestLink({pores, rough}, mat, 'Options', flpm.options('Body', Bb), 'Map', Wa.map);
fprintf('Median strength: axial %.0f MPa, bending %.0f MPa\n', Wa.median, Wb.median);
