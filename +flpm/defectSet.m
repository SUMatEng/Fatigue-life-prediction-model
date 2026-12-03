function set = defectSet(sizeMm, depthMm, positionMm, varargin)
%FLPM.DEFECTSET  Build a defect set from explicit vectors.
%
%   set = flpm.defectSet(size, depth, position)
%   set = flpm.defectSet(size, depth, position, 'Axial', y, 'Population', p)
%
%     size      sqrt(area) of each defect, mm
%     depth     depth of the defect centre below the free surface, mm
%     position  position of the centre along the free surface, mm
%               (only relative positions matter; scalar = all at one place)
%     'Axial'   position along the load axis, mm (default: all in one plane)
%     'Aspect'  aspect ratio of each defect in the plane normal to the load
%               (long/short; default 1, a disc). The size stays the
%               sqrt(area) of the defect.
%     'Tilt'    angle of the long axis to the free surface, degrees
%               (0 = parallel to the surface, 90 = pointing at it)
%     'Shielding', 'Release'  roughness valleys only (see
%               flpm.defectPopulation): geometry factor F of the valley
%               with K = F sigma sqrt(pi depth) (NaN for other defects)
%               and release length, mm
%     'KFactor' factor on K of each defect (irregular voids:
%               flpm.internal.irregularFactor, 1.05 + (1 - solidity))
%     'Kt'      peak stress of each void over the remote stress, for smooth
%               blunt voids (gas pores): flpm.internal.bluntKt(height
%               along the load / mean in-plane diameter). Default Inf:
%               crack-like, the sqrt(area) rule without correction
%   NaN entries (padding of variable-length rows) are removed.
ip = inputParser;
ip.addParameter('Population', []);
ip.addParameter('Axial', []);
ip.addParameter('Aspect', []);
ip.addParameter('Tilt', []);
ip.addParameter('Shielding', []);
ip.addParameter('Release', []);
ip.addParameter('KFactor', []);
ip.addParameter('Kt', []);
ip.parse(varargin{:});
n = numel(sizeMm);
v = {sizeMm(:), depthMm(:) .* ones(n, 1), positionMm(:) .* ones(n, 1)};
if any(cellfun(@numel, v) ~= n)
    error('flpm:defectSet:length', 'All vectors must have the same length.');
end
keep = ~any(isnan([v{:}]), 2);
if ~isempty(ip.Results.Axial)
    keep = keep & ~isnan(ip.Results.Axial(:) .* ones(n, 1));
end
set = struct('size', v{1}(keep), 'depth', v{2}(keep), 'position', v{3}(keep));
if ~isempty(ip.Results.Axial)
    y = ip.Results.Axial(:) .* ones(n, 1);
    set.axial = y(keep);
end
if ~isempty(ip.Results.Aspect)
    q = ip.Results.Aspect(:) .* ones(n, 1);
    set.aspect = q(keep);
end
if ~isempty(ip.Results.Tilt)
    q = ip.Results.Tilt(:) .* ones(n, 1);
    set.tilt = q(keep);
end
if ~isempty(ip.Results.Shielding)
    q = ip.Results.Shielding(:) .* ones(n, 1);
    set.shielding = q(keep);
    q = Inf(n, 1);
    if ~isempty(ip.Results.Release), q = ip.Results.Release(:) .* ones(n, 1); end
    set.release = q(keep);
end
if ~isempty(ip.Results.Kt)
    q = ip.Results.Kt(:) .* ones(n, 1);
    set.kt = q(keep);
end
if ~isempty(ip.Results.KFactor)
    q = ip.Results.KFactor(:) .* ones(n, 1);
    set.kfactor = q(keep);
end
if ~isempty(ip.Results.Population)
    p = ip.Results.Population(:) .* ones(n, 1);
    set.population = p(keep);
end
end
