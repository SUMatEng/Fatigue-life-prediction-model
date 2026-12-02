function pop = surfaceFromProfiles(profiles, varargin)
%FLPM.SURFACEFROMPROFILES  Surface (roughness) population from measured profiles.
%
%   pop = flpm.surfaceFromProfiles({'sample23_0min.txt', 'sample24_0min.txt'})
%   pop = flpm.surfaceFromProfiles({[x1 z1], [x2 z2]})       % mm, z upwards
%   pop = flpm.surfaceFromProfiles([Rv RSm])                % mm, no profile
%
%   Input, one of
%     * file names (char, string or cell) of Mahr MarSurf text exports
%       ([PROFILE_VALUES] lines "i=x z flag", mm);
%     * a cell array of N x 2 matrices [x z], mm, traced along the load
%       axis;
%     * the output of flpm.profileValleys (struct array);
%     * [Rv RSm], mm: mean valley depth and mean spacing only. Every
%       valley then has depth Rv and the periodic-notch shielding of
%       Murakami (flpm.roughnessShielding). This cannot tell surfaces
%       with the same Rv and RSm apart and is the weaker route. Since
%       all valleys are the same, one valley per bar is placed: the
%       shielding by its neighbours is already in Y_R, and further
%       valleys would only add interaction between identical valleys,
%       counting that shielding a second time.
%
%   From profiles, every valley is an edge crack of its depth, shielded by
%   its actual neighbours (flpm.profileValleys); the valleys deeper than
%   a threshold u form the population, with an exponential excess depth
%   and the measured shielding factors (flpm.roughnessPopulation).
%
%   Name-value pairs
%     'Cutoff'        Gaussian filter cutoff, mm                       [0.8]
%     'Threshold'     u, mm               [75th percentile of the depths]
%     'Tail'          'exponential' | 'gp' (generalised Pareto; a negative
%                     shape bounds the valley depth)       ['exponential']
%     'ValleyAspect'  half-length of a valley along the surface over its
%                     depth; a line profile does not measure it        [10]
%     'Name'          label                                     ['surface']
%
%   See also flpm.fatigueLimit, flpm.profileValleys, flpm.roughnessPopulation.

ip = inputParser;
ip.FunctionName = 'flpm.surfaceFromProfiles';
ip.addParameter('Cutoff', 0.8);
ip.addParameter('Threshold', []);
ip.addParameter('ValleyAspect', 10);
ip.addParameter('Tail', 'exponential');
ip.addParameter('Name', 'surface');
ip.parse(varargin{:});
o = ip.Results;

if isnumeric(profiles) && numel(profiles) == 2
    pop = periodic(profiles(1), profiles(2), o);
    return
end
if ischar(profiles) || isstring(profiles), profiles = cellstr(profiles); end
if isstruct(profiles) && isfield(profiles, 'F')
    V = profiles;
elseif iscell(profiles)
    V = cell(numel(profiles), 1);
    for k = 1:numel(profiles)
        p = profiles{k};
        if ischar(p) || isstring(p), p = readMahr(p); end
        if ~(isnumeric(p) && size(p, 2) == 2)
            error('flpm:surfaceFromProfiles:input', 'Profile %d is not an N x 2 [x z] matrix.', k);
        end
        V{k} = flpm.profileValleys(p(:,1), p(:,2), 'Cutoff', o.Cutoff);
    end
    V = [V{:}];
else
    error('flpm:surfaceFromProfiles:input', ...
        'Give profile files, a cell of [x z] matrices, flpm.profileValleys output or [Rv RSm].');
end
pop = flpm.roughnessPopulation(V, 'Threshold', o.Threshold, 'Tail', o.Tail, ...
    'ValleyAspect', o.ValleyAspect, 'Name', o.Name);
pop.fit.periodic = false;
pop.fit.Rv = mean([V.Rv]);
pop.fit.RSm = mean([V.RSm]);
end

function pop = periodic(Rv, RSm, o)
if ~(Rv > 0 && RSm > 0)
    error('flpm:surfaceFromProfiles:input', 'Rv and RSm must be positive (mm).');
end
YR = flpm.roughnessShielding(Rv, RSm);
if isnan(YR)
    error('flpm:surfaceFromProfiles:input', 'Rv/RSm = %.3g is outside Murakami''s range.', Rv / RSm);
end
ar = o.ValleyAspect;
pop = flpm.defectPopulation('surface', 'Size', Rv, 'ShieldingFactor', YR, ...
    'ValleyAspect', ar, 'Count', 1, 'Name', o.Name);
pop.fit = struct('periodic', true, 'Rv', Rv, 'RSm', RSm, 'medianF', YR);
end

function p = readMahr(file)
txt = fileread(file);
k = strfind(txt, '[PROFILE_VALUES]');
if isempty(k)
    error('flpm:surfaceFromProfiles:file', '%s is not a MarSurf text export.', file);
end
v = textscan(txt(k + 16:end), '%*f=%f %f %*f');
p = [v{1} v{2}];
end
