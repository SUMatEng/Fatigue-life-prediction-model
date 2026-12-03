function k = constants()
%CONSTANTS  Fixed constants of the model (Murakami sqrt(area) framework).
%   Yinternal   geometry factor of an internal defect, K = 0.5 s sqrt(pi sqrt(area))
%   Ysurface    geometry factor of a surface defect (0.65)
%   Ybreak      geometry factor of a crack that started at a sub-surface
%               defect and has broken through its ligament to the free
%               surface: 0.72 (FE 0.67 to 0.75 up to one equivalent radius
%               of growth after break-through, 5 cases, 2 Dec 2026).
%               Defects that break the surface from the start (pits,
%               valleys) keep Ysurface (FE 0.59 to 0.69)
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
%               1.05 + (1 - S) (docs/MODEL.md, Flat-disk check). The
%               factor decays linearly to 1 as the crack grows out of the
%               void (flpm.internal.stressIntensity)
%   bluntScale, bluntExponent  smooth blunt void (flpm.internal.bluntFactor):
%               K/K_rule = [1 + (es/e)^p]^(-1/(2p)), es = bluntScale/Kt^2,
%               p = bluntExponent; fitted to FE of 32 smooth voids
%               (3.3 % scatter, 3 Dec 2026)
%   KirregularDecay  smallest relative growth of sqrt(area) over which the
%               factor of an irregular void decays to 1 (0.3)
k.bluntScale = 0.385;
k.bluntExponent = 1.735;
k.Yinternal = 0.5;
k.Ysurface  = 0.65;
k.Ybreak    = 0.72;
k.proximity = 0.8;
k.rpFactor  = 1 / (6*pi);
k.Kirregular = 1.25;
k.KirregularDecay = 0.3;
end
