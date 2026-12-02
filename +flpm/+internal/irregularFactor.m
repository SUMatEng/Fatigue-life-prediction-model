function f = irregularFactor(solidity)
%IRREGULARFACTOR  Factor on K of an irregular (lack-of-fusion) void.
%   f = flpm.internal.irregularFactor(S) with S the solidity of the
%   projected outline in the plane normal to the load (projected area over
%   the area of its convex hull, 0 < S <= 1):
%       f = 1.05 + (1 - S)
%   f = flpm.internal.irregularFactor() or S = NaN (solidity unknown) gives
%   the conservative constant 1.25 (flpm.internal.constants, Kirregular).
%
%   Fitted to FE of 47 synthetic lack-of-fusion voids (2 Dec 2026, crack
%   advanced 0.3 r_eq from the void; residual sd 0.04): medians 1.03 for
%   S > 0.98, 1.07 for 0.95 to 0.98, 1.15 for 0.90 to 0.95, 1.23 below
%   0.85. Tested for S = 0.79 to 0.99; the factor is relative to the
%   sqrt(area) K with the aspect-ratio factor (docs/MODEL.md, Flat-disk
%   check). Regular pores carry no factor (1).
k = flpm.internal.constants();
if nargin < 1 || isempty(solidity), solidity = NaN; end
if any(solidity(:) <= 0 | solidity(:) > 1)
    error('flpm:irregular:solidity', 'Solidity must lie in (0, 1].');
end
f = 1.05 + (1 - solidity);
f(isnan(solidity)) = k.Kirregular;
end
