%% Example 0 - The tool: fatigue limit of a bar from its pores and surface
% flpm.fatigueLimit is the one call a user needs. Here the pores are a
% synthetic stand-in for an XCT export (x, y, z, sqrtArea in mm, bar axis
% at x = y = 0, load axis z); replace them with your own table. The
% surface is given by Rv and RSm; measured profiles are better:
%   'Surface', {'sample23_0min.txt', 'sample24_0min.txt'}

rs = RandStream('mrg32k3a', 'Seed', 1);
n = 2000;                                     % pores in a 7.3 mm bar, 8 mm scanned
rho = 3.6 * sqrt(rand(rs, n, 1));
th  = 2 * pi * rand(rs, n, 1);
pores = table(rho .* cos(th), rho .* sin(th), 8 * rand(rs, n, 1), ...
    exp(log(0.025) + 0.35 * randn(rs, n, 1)), ...
    'VariableNames', {'x', 'y', 'z', 'sqrtArea'});

% quick look: closed form, no interaction (seconds)
flpm.fatigueLimit('Ti64-AN', 'Diameter', 7.3, 'GaugeLength', 10, ...
    'Pores', pores, 'Surface', [0.020 0.160], 'Method', 'fast')

% the full model: simulated bars, interaction, 3D, finite section (minutes)
P = flpm.fatigueLimit('Ti64-AN', 'Diameter', 7.3, 'GaugeLength', 10, ...
    'Pores', pores, 'Surface', [0.020 0.160], 'NumBars', 100);
disp(P.quantiles); disp(P.governing)
