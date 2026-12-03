function f = bluntFactor(e, Kt)
%BLUNTFACTOR  Factor on K of a crack growing out of a smooth blunt void.
%   f = flpm.internal.bluntFactor(e, Kt)
%   e    relative growth of sqrt(area) out of the void, sqrt(area)/sqrt(area0) - 1,
%        including the intrinsic crack length (flpm.internal.bluntStart)
%   Kt   peak stress of the uncracked void over the remote stress
%        (flpm.internal.bluntKt); Inf = crack-like, f = 1
%
%   f = [1 + (es/e)^p]^(-1/(2p)),  es = 0.385 / Kt^2,  p = 1.735
%
%   It joins a short crack in the notch field of the void (K rising with
%   sqrt(e)) to the sqrt(area) rule (f = 1). FE of 32 smooth voids,
%   internal and surface pits, 412 growth states, 3.3 % scatter
%   (docs/MODEL.md, Smooth blunt voids). Not fitted to irregular voids or
%   roughness valleys.
k = flpm.internal.constants();
es = k.bluntScale ./ Kt.^2;
f = (1 + (es ./ max(e, realmin)).^k.bluntExponent).^(-1 / (2 * k.bluntExponent));
f(~isfinite(Kt)) = 1;
end
