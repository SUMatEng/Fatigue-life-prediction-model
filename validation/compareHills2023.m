function R = compareHills2023(dataFolder, varargin)
%COMPAREHILLS2023  Predicted fatigue limits for the etched Ti-6Al-4V of Hills et al.
%
%   R = compareHills2023(dataFolder)
%   R = compareHills2023(dataFolder, 'NumBars', 40, 'Seed', 1)
%   R = compareHills2023(dataFolder, 'LRcurve', [])   % El Haddad length
%
%   Hills, Malcolm, Dhansay & Becker, Int. J. Fatigue 175 (2023) 107774:
%   EOS M280 Ti-6Al-4V, 920 C / 2 h, chemically etched 0, 5, 15 and 90 min,
%   axial, R = 0.1, run-out 5e6 cycles. Fatigue limits (amplitude, read
%   from the staircase on a 20 MPa grid): about 130, 150, 170 and 190 MPa.
%
%   The data are not in this repository. dataFolder must hold
%     Collated_Porosity_Database/XCT_Pore_Data_rebuilt.csv   (bars S1-S3)
%     _population_check/profiles/*_{0,5,15}min.txt            (Mahr profiles)
%   The scanned bars and the profiled samples are from the same machine and
%   laboratory; whether they are the fatigue specimens of the paper is not
%   confirmed, and the gauge dimensions are assumed. The 90 min condition
%   is predicted from the pores alone (smooth surface): the etch also
%   opens pores to the surface, which the pore table does not describe.
ip = inputParser;
ip.addParameter('NumBars', 40);
ip.addParameter('Seed', 1);
ip.addParameter('GaugeLength', 10);
ip.addParameter('LRcurve', 'default');   % R-curve build-up length (mm); [] = El Haddad rule
ip.parse(varargin{:});
o = ip.Results;
mat = flpm.material('Ti64-AN');
if ~ischar(o.LRcurve), mat.lRcurve = o.LRcurve; end

T = readtable(fullfile(dataFolder, 'Collated_Porosity_Database', 'XCT_Pore_Data_rebuilt.csv'));
ids = {'Ti64_M280_SU_J_S1', 'Ti64_M280_SU_J_S2', 'Ti64_M280_SU_J_S3'};
P = zeros(0, 4);  z0 = 0;  D = 0;
for k = 1:numel(ids)
    t = T(strcmp(T.dataset_id, ids{k}), :);
    x = t.x_um / 1e3;  y = t.y_um / 1e3;  z = t.z_um / 1e3;
    a = sqrt(t.proj_area_xy_um2) / 1e3;                 % load axis z
    xc = (max(x) + min(x)) / 2;  yc = (max(y) + min(y)) / 2;
    D = max(D, 2 * max(hypot(x - xc, y - yc) + a / sqrt(pi)));
    P = [P; x - xc, y - yc, z - min(z) + z0, a]; %#ok<AGROW>
    z0 = z0 + max(z) - min(z);
end
D = ceil(D * 20) / 20;                                  % envelope of the pores, to 0.05 mm

prof = fullfile(dataFolder, '_population_check', 'profiles');
cond = {'0 min', '5 min', '15 min', '90 min (pores only)'};
tag = {'0min', '5min', '15min', ''};
measured = [130 150 170 190];
R = struct('condition', cond, 'measured', num2cell(measured), 'amplitude', [], ...
    'p10', [], 'p90', [], 'governing', [], 'scanned', [], 'seconds', []);
for k = 1:numel(cond)
    surf = [];
    if ~isempty(tag{k})
        f = dir(fullfile(prof, ['*_' tag{k} '.txt']));
        surf = fullfile({f.folder}, {f.name});
    end
    t0 = tic;
    Q = flpm.fatigueLimit(mat, 'Diameter', D, 'GaugeLength', o.GaugeLength, ...
        'Pores', P, 'Surface', surf, 'SurfaceTail', 'exponential', 'LoadRatio', 0.1, ...
        'RunOut', 5e6, 'NumBars', o.NumBars, 'Seed', o.Seed);
    q = Q.quantiles;
    R(k).amplitude = Q.amplitude;
    R(k).p10 = q.amplitude(q.probability == 0.1);
    R(k).p90 = q.amplitude(q.probability == 0.9);
    R(k).governing = Q.governing;
    if isfield(Q, 'scanned'), R(k).scanned = Q.scanned.amplitude; end
    R(k).seconds = toc(t0);
    fprintf('%-22s measured %3d   predicted %5.1f (10-90 %%: %5.1f to %5.1f) MPa amplitude\n', ...
        cond{k}, measured(k), R(k).amplitude, R(k).p10, R(k).p90);
end
end
