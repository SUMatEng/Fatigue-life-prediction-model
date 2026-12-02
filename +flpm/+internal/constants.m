function k = constants()
%CONSTANTS  Fixed constants of the model (Murakami sqrt(area) framework).
%   Yinternal   geometry factor of an internal defect, K = 0.5 s sqrt(pi sqrt(area))
%   Ysurface    geometry factor of a surface defect (0.65)
%   proximity   Murakami's rule: an internal defect whose ligament to the
%               free surface is h <= r/0.8 (r = equivalent-circle radius)
%               is treated as a surface defect enclosing the ligament.
%               No longer applied to K (flpm.internal.surfaceFactor and
%               crack growth through the ligament replace it); it only
%               sets where flpm.arrestMap splits its depth grid.
%   rpFactor    cyclic plastic-zone size rp = rpFactor (Kmax/sigma0)^2,
%               Acta Mater. 237 (2022) Eq. 12
%   Kirregular  factor on K of an irregular (lack-of-fusion) void whose
%               outline solidity is not known: 1.25, the upper end of FE of
%               47 such voids (solidity down to 0.79). With a known
%               solidity S use flpm.internal.irregularFactor(S) =
%               1.05 + (1 - S) (docs/MODEL.md, Flat-disk check)
k.Yinternal = 0.5;
k.Ysurface  = 0.65;
k.proximity = 0.8;
k.rpFactor  = 1 / (6*pi);
k.Kirregular = 1.25;
end
