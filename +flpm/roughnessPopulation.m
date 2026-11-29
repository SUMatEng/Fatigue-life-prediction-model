function pop = roughnessPopulation(V, varargin)
%FLPM.ROUGHNESSPOPULATION  Surface population from measured profiles.
%
%   V   = flpm.profileValleys(x, z);              % one struct per profile
%   pop = flpm.roughnessPopulation([V1 V2 ...], 'Threshold', 0.02)
%
%   Peaks over threshold on the valley depth: the exceedances of the
%   depth above u are fitted by an exponential distribution (or a
%   generalised Pareto distribution with 'Tail', 'gp'). Each sampled
%   valley takes the geometry factor F of one of the measured valleys
%   above u, drawn at random, and the median release length of those
%   valleys. See flpm.defectPopulation ('surface') for how a valley
%   enters the model.
%
%   Name-value pairs
%     'Threshold'     u, mm (default: the 75th percentile of all depths)
%     'Tail'          'exponential' | 'gp'                    ['exponential']
%     'ValleyAspect'  half-length of a valley along the surface over its
%                     depth                                            [10]
%     'Density'       'area': valleys per mm^2, the count per mm of
%                     profile divided by the valley length
%                     2 ValleyAspect (u + mean exceedance);
%                     'length': valleys per mm of profile            ['area']
%     'Name'          label                                    ['roughness']
%
%   The valley length along the surface is not measured by a line
%   profile; 'ValleyAspect' is an assumption until areal data exist.
%
%   See also flpm.profileValleys, flpm.defectPopulation.

ip = inputParser;
ip.FunctionName = 'flpm.roughnessPopulation';
ip.addParameter('Threshold', []);
ip.addParameter('Tail', 'exponential');
ip.addParameter('ValleyAspect', 10);
ip.addParameter('Density', 'area');
ip.addParameter('Name', 'roughness');
ip.parse(varargin{:});
o = ip.Results;

d = vertcat(V.depth);
F = vertcat(V.F);
lam = vertcat(V.release);
L = sum([V.length]);
u = o.Threshold;
if isempty(u), u = prctile(d, 75); end
ex = d > u;
if nnz(ex) < 5
    error('flpm:roughnessPopulation:few', 'Fewer than 5 valleys exceed the threshold of %.4g mm.', u);
end
y = d(ex) - u;
switch validatestring(o.Tail, {'exponential', 'gp'})
    case 'exponential'
        dist = makedist('Exponential', 'mu', mean(y));
    case 'gp'
        q = gpfit(y);
        dist = makedist('GeneralizedPareto', 'k', q(1), 'sigma', q(2), 'theta', 0);
end
rel = median(lam(ex), 'omitnan');
if isnan(rel), rel = Inf; end
args = {'Size', dist, 'SizeOffset', u, 'ShieldingFactor', F(ex), ...
    'ReleaseLength', rel, 'ValleyAspect', o.ValleyAspect, 'Name', o.Name};
perLength = nnz(ex) / L;
switch validatestring(o.Density, {'area', 'length'})
    case 'area'
        pop = flpm.defectPopulation('surface', args{:}, ...
            'CountPerArea', perLength / (2 * o.ValleyAspect * (u + mean(y))));
    case 'length'
        pop = flpm.defectPopulation('surface', args{:}, 'CountPerLength', perLength);
end
pop.fit = struct('tail', lower(o.Tail), 'threshold', u, 'nExceedances', nnz(ex), 'profileLength', L, ...
    'perLength', perLength, 'meanExceedance', mean(y), 'medianF', median(F(ex)), ...
    'releaseLength', rel);
end
