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
%   Kirregular  factor on K of an irregular (lack-of-fusion) void with
%               re-entrant outline: FE of six such shapes gave the highest K
%               on the front 1.02 to 1.14 times the sqrt(area) value with
%               the aspect-ratio factor (docs/MODEL.md, Flat-disk check)
k.Yinternal = 0.5;
k.Ysurface  = 0.65;
k.proximity = 0.8;
k.rpFactor  = 1 / (6*pi);
k.Kirregular = 1.10;
end
