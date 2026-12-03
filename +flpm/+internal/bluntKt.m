function Kt = bluntKt(q)
%BLUNTKT  Peak stress of a smooth void from its height ratio.
%   Kt = flpm.internal.bluntKt(q)
%   q = height of the void along the load / its mean diameter in the
%   plane normal to the load (1 for a sphere, below 1 for a flat void).
%   Kt = 1 + 1.18 / q^0.965: fit to FE of smooth ellipsoidal voids, 12 %
%   rms. A flat void (q -> 0) is crack-like (Kt -> Inf). NaN or empty q
%   gives Inf (no correction).
if isempty(q), Kt = Inf; return, end
if any(q(:) < 0)
    error('flpm:blunt:ratio', 'Height ratios must be >= 0.');
end
Kt = 1 + 1.18 ./ q.^0.965;
Kt(isnan(q)) = Inf;
end
