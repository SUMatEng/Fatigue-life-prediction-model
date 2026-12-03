function S = bluntStart(S, mat)
%BLUNTSTART  Intrinsic crack length at smooth blunt voids.
%   S = flpm.internal.bluntStart(S, mat) sets S.e0, the intrinsic crack
%   length a0e = (1/pi)(dKth,eff / (Ysurface dSigma_e))^2 relative to the
%   equivalent radius of every void. The crack that grows out of a blunt
%   void starts with this length: without it K would be zero at the void
%   and there would be no finite onset.
if ~isfield(S, 'kt'), return, end
k = flpm.internal.constants();
a0e = (1/pi) * (mat.dKth_eff / (k.Ysurface * mat.dSigma_e))^2;      % m
S.e0 = a0e ./ (S.a0 / sqrt(pi));
end
