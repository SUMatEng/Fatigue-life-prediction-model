function B = body(type, varargin)
%FLPM.BODY  The 3D body that contains the defects: geometry and stress field.
%
%   B = flpm.body('roundBar', 'Diameter', 7.3, 'GaugeLength', 10)
%   B = flpm.body('roundBar', 'Diameter', 7.3, 'GaugeLength', 10, 'Loading', 'bending')
%   B = flpm.body('halfSpace')                       % default of the model
%   opts = flpm.options('Body', B);                  % use it in every calculation
%
%   set = B.fromCartesian(x, y, z, sqrtArea)         % XCT coordinates -> defect set
%   set = B.fromCartesian(x, y, z, sqrtArea, 'Aspect', ar, 'Tilt', t)
%   [x, y, z] = B.toCartesian(depth, position, axial)
%
%   Without a body the model is a half-space under uniform stress: defects
%   are located by depth below a flat free surface, and nothing limits the
%   crack size. A round bar adds
%     * the coordinates: load axis z, cross-section (x, y); depth = R - rho,
%       position = R * theta along the circumference, axial = z;
%     * the local stress at each defect, dSigma * f(depth, position, axial):
%         'axial'            f = 1
%         'bending'          f = (rho/R) cos(theta), plane bending with the
%                            maximum at theta = 0; f <= 0 (compression
%                            side) does not grow
%         'rotatingBending'  f = rho/R, every point sees the full range of
%                            its radius
%       or any 'StressField', @(depth, position, axial) f (mm in, relative
%       stress out), e.g. interpolated from an FE solution;
%     * the end of the calculation: besides Kmax >= KIC, the bar fails when
%       the net-section stress reaches the flow stress,
%       sigma_max / (1 - crackArea / sectionArea) >= sigma0
%       (status 'netSection'), so cracks cannot outgrow the section.
%
%     * the stress that drives each crack: the field is evaluated over
%       the crack (centre and 2/3 of the way to its front, which is exact
%       for a linear gradient), so it follows the crack as it grows;
%     * a finite-section correction of K (Forman-Shivakumar for surface
%       cracks, Benthem-Koiter for internal ones), as a ratio to the
%       small-crack limit (flpm.internal.stressIntensity).
%
%   Approximations (see docs/MODEL.md, 3D body): in-plane distances
%   between defects are measured in the unrolled (depth, position) plane,
%   exact at the surface and too large by R/(R - depth) for deep defects;
%   the finite-section correction is that of tension, also in bending.
%
%   Name-value pairs
%     'Diameter'     mm (roundBar, required)
%     'GaugeLength'  mm along the load axis                              [0]
%     'Loading'      'axial' | 'bending' | 'rotatingBending'       ['axial']
%     'StressField'  @(depth, position, axial) relative stress; overrides
%                    'Loading'                                          [[]]
%
%   See also flpm.options, flpm.plotBody, flpm.monteCarlo, flpm.weakestLink.

if nargin < 1, type = 'halfSpace'; end
type = validatestring(type, {'halfSpace', 'roundBar'});
ip = inputParser;
ip.FunctionName = 'flpm.body';
ip.addParameter('Diameter', []);
ip.addParameter('GaugeLength', 0, @(x) isscalar(x) && x >= 0);
ip.addParameter('Loading', 'axial');
ip.addParameter('StressField', [], @(x) isempty(x) || isa(x, 'function_handle'));
ip.parse(varargin{:});
o = ip.Results;

B.type = type;
B.gaugeLength = o.GaugeLength;
B.loading = validatestring(o.Loading, {'axial', 'bending', 'rotatingBending'});
B.diameter = Inf;
B.sectionArea = Inf;
B.surfaceLength = [];
switch type
    case 'halfSpace'
        if ~strcmp(B.loading, 'axial')
            error('flpm:body:loading', 'A half-space has uniform stress; give a ''StressField'' instead.');
        end
        B.stressField = [];
        B.fromCartesian = @(x, y, z, a, varargin) flpm.defectSet(a, y, x, 'Axial', z, varargin{:});
        B.toCartesian = @(dep, pos, ax) deal(pos, dep, ax);
    case 'roundBar'
        D = o.Diameter;
        if ~(isscalar(D) && isfinite(D) && D > 0)
            error('flpm:body:diameter', 'A round bar needs a positive ''Diameter'' (mm).');
        end
        R = D / 2;
        B.diameter = D;
        B.sectionArea = pi * R^2;
        B.surfaceLength = pi * D;
        switch B.loading
            case 'axial',            B.stressField = [];
            case 'bending',          B.stressField = @(dep, pos, ax) (1 - dep / R) .* cos(pos / R);
            case 'rotatingBending',  B.stressField = @(dep, pos, ax) (1 - dep / R) + 0 * pos;
        end
        B.fromCartesian = @(x, y, z, a, varargin) fromCyl(x, y, z, a, R, varargin{:});
        B.toCartesian = @(dep, pos, ax) toCyl(dep, pos, ax, R);
end
if ~isempty(o.StressField)
    B.stressField = o.StressField;
    B.loading = 'custom';
end
end

function set = fromCyl(x, y, z, a, R, varargin)
% Cross-section coordinates relative to the bar axis.
rho = hypot(x(:), y(:));
if any(rho > R * 1.02)
    error('flpm:body:outside', ['Defect centres lie outside the bar (largest radius %.3f mm, ' ...
        'R = %.3f mm). Subtract the bar axis from x and y first.'], max(rho), R);
end
set = flpm.defectSet(a(:), max(R - rho, 0), R * atan2(y(:), x(:)), 'Axial', z(:), varargin{:});
end

function [x, y, z] = toCyl(dep, pos, ax, R)
rho = R - dep;
x = rho .* cos(pos / R);
y = rho .* sin(pos / R);
z = ax + 0 * x;
end
