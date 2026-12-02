function r = alignRadius(S)
%ALIGNRADIUS  Radius of every crack for interaction and plane alignment.
%   The penny crack of equal area; for a roughness valley (a long shallow
%   groove) its depth, so that a valley acts on its surroundings over
%   distances that scale with its depth, not with its length.
r = S.a / sqrt(pi);
if isfield(S, 'F0')
    rough = ~isnan(S.F0);
    if any(rough)
        [~, ~, h] = flpm.internal.shape(S);
        r(rough) = h(rough);
    end
end
end
