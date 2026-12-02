function rho = polarRadius(b, c, tilt, phi)
%POLARRADIUS  Radius of an ellipse (semi-axes b <= c, long axis at angle
%   tilt to the free surface) in the in-plane direction phi.
rho = b .* c ./ sqrt((b .* cos(phi - tilt)).^2 + (c .* sin(phi - tilt)).^2);
end
