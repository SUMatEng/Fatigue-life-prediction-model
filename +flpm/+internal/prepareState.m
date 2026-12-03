function S = prepareState(defects)
%PREPARESTATE  Convert a defect set (mm, public API) to the SI solver state.
%   defects: struct with column (or row) vectors
%       size      sqrt(area) of the whole defect, mm
%       depth     depth of the defect centre below the free surface, mm (>= 0)
%       position  position of the centre along the free surface, mm
%     optional
%       axial     position along the load axis, mm (default 0: one plane)
%       aspect    aspect ratio of the defect in the plane normal to the
%                 load, long/short (values below 1 are inverted)
%       tilt      angle of the long axis to the free surface, degrees
%       kfactor   factor on K of each defect (irregular voids:
%                 flpm.internal.irregularFactor; default 1). It is the
%                 value at the void; it decays to 1 with crack growth
%                 (flpm.internal.stressIntensity)
%       kt        peak stress of each void over the remote stress, for
%                 smooth blunt voids (flpm.internal.bluntKt; default Inf:
%                 crack-like, no correction)
n = numel(defects.size);
req = {'size', 'depth', 'position'};
for k = 1:numel(req)
    if ~isfield(defects, req{k}) || numel(defects.(req{k})) ~= n
        error('flpm:defects:field', ...
            'Defect field "%s" missing or of the wrong length.', req{k});
    end
end
if n == 0
    error('flpm:defects:empty', 'The defect set is empty.');
end
sz = defects.size(:);
if any(~isfinite(sz)) || any(sz <= 0)
    error('flpm:defects:size', 'Defect sizes must be positive and finite.');
end
dep = defects.depth(:);
if any(~isfinite(dep)) || any(dep < 0)
    error('flpm:defects:depth', 'Defect depths must be finite and >= 0.');
end
S.a   = sz / 1000;                 % sqrt(area) of the disc, m
S.z   = dep / 1000;                % centre depth, m
S.s   = defects.position(:) / 1000;
if isfield(defects, 'axial') && ~isempty(defects.axial)
    S.y = defects.axial(:) .* ones(n, 1) / 1000;
else
    S.y = zeros(n, 1);
end
S.ar0 = ones(n, 1);                % aspect ratio (long/short) at size a0
S.a0 = S.a;
S.tilt = zeros(n, 1);              % long axis to the free surface, rad
if isfield(defects, 'aspect') && ~isempty(defects.aspect)
    ar = defects.aspect(:) .* ones(n, 1);
    if any(~isfinite(ar)) || any(ar <= 0)
        error('flpm:defects:aspect', 'Aspect ratios must be positive and finite.');
    end
    S.ar0 = max(ar, 1 ./ ar);
end
if isfield(defects, 'tilt') && ~isempty(defects.tilt)
    S.tilt = defects.tilt(:) .* ones(n, 1) * pi / 180;
end
S.F0 = NaN(n, 1);                  % roughness valley: geometry factor, else NaN
S.lam = Inf(n, 1);                 % release length of the shielding, m
if isfield(defects, 'shielding') && ~isempty(defects.shielding)
    S.F0 = defects.shielding(:) .* ones(n, 1);
    if isfield(defects, 'release') && ~isempty(defects.release)
        S.lam = defects.release(:) .* ones(n, 1) / 1000;
    end
end
S.kf = ones(n, 1);                 % factor on K (irregular voids), else 1
if isfield(defects, 'kfactor') && ~isempty(defects.kfactor)
    kf = defects.kfactor(:) .* ones(n, 1);
    if any(~isfinite(kf)) || any(kf <= 0)
        error('flpm:defects:kfactor', 'K factors must be positive and finite.');
    end
    S.kf = kf;
end
S.kt = Inf(n, 1);                  % peak stress of a smooth blunt void; Inf = crack-like
if isfield(defects, 'kt') && ~isempty(defects.kt)
    kt = defects.kt(:) .* ones(n, 1);
    if any(isnan(kt)) || any(kt < 1)
        error('flpm:defects:kt', 'Kt of a void must be >= 1 (Inf = crack-like).');
    end
    S.kt = kt;
end
S.kt(~isnan(S.F0)) = Inf;          % roughness valleys keep their own rule
S.e0 = zeros(n, 1);                % intrinsic crack length / radius (flpm.internal.bluntStart)
[~, ~, h0] = flpm.internal.shape(S);
S.sub0 = S.z > h0;                 % starts below the surface (ligament intact)
S.d0 = S.a0 ./ sqrt(pi * S.ar0);   % initial depth of a valley (its short semi-axis)
S.env = zeros(n, 1);               % linked crack: envelope factor on Y, else 0
S.ext = zeros(n, 1);               % crack extension Delta a: advance of the front, m
S.id  = (1:n)';                    % original index
S.dK  = zeros(n, 1);               % last nominal dK
end
