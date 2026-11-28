function fig = plotBody(x, B, varargin)
%FLPM.PLOTBODY  3D view of the defects and cracks in the body.
%
%   B   = flpm.body('roundBar', 'Diameter', 7.3, 'GaugeLength', 10);
%   r   = flpm.fatigueLife(dSigma, set, mat, flpm.options('Body', B, 'RecordHistory', true));
%   fig = flpm.plotBody(r, B)                       % state at the end
%   fig = flpm.plotBody(r, B, 'Frame', k)           % snapshot k of r.frames
%   flpm.plotBody(r, B, 'Animate', 'bar.gif')       % growth as a GIF
%   fig = flpm.plotBody(set, B)                     % a defect set as sampled or measured
%
%   Left: the body (round bar, load axis vertical; or the half-space, free
%   surface on top) with every defect drawn as the disc of its sqrt(area)
%   on its own plane normal to the load. Right: the cross-section seen
%   along the load axis; defects on the plane of the governing crack are
%   filled, those on other planes (axial distance above the sum of the
%   radii) are pale with a dotted edge. Colours: red the governing crack
%   (largest dK), blue cracks that have grown, grey dormant defects.
%   Discs are clipped at the free surface.
%
%   Name-value pairs
%     'Frame'      snapshot to show                                  [last]
%     'Animate'    GIF file; snapshots evenly spread in crack size
%     'MaxImages'  images in the GIF                                   [60]
%     'Delay'      seconds per image                                  [0.15]
%     'View'       [azimuth elevation] of the 3D panel             [-35 18]
%     'Visible'    'on' | 'off'                                       ['on']
%
%   See also flpm.body, flpm.extras.plotProgression, flpm.fatigueLife.

if nargin < 2 || isempty(B), B = flpm.body('halfSpace'); end
ip = inputParser;
ip.FunctionName = 'flpm.plotBody';
ip.addParameter('Frame', []);
ip.addParameter('Animate', '');
ip.addParameter('MaxImages', 60);
ip.addParameter('Delay', 0.15);
ip.addParameter('View', [-35 18]);
ip.addParameter('Visible', 'on');
ip.parse(varargin{:});
o = ip.Results;

if isfield(x, 'frames')
    F = x.frames;
    head = sprintf('\\Delta\\sigma = %.0f MPa', x.stress);
elseif isfield(x, 'size')
    n = numel(x.size);
    ax0 = zeros(n, 1);
    if isfield(x, 'axial') && ~isempty(x.axial), ax0 = x.axial(:) .* ones(n, 1); end
    F = struct('N', 0, 'size', x.size(:), 'depth', x.depth(:), 'position', x.position(:), ...
        'axial', ax0, 'id', (1:n)', 'dK', x.size(:), 'gamma', ones(n, 1));
    if isfield(x, 'aspect') && ~isempty(x.aspect)
        F.aspect = max(x.aspect(:), 1 ./ x.aspect(:)) .* ones(n, 1);
        F.tilt = zeros(n, 1);
        if isfield(x, 'tilt') && ~isempty(x.tilt), F.tilt = x.tilt(:) .* ones(n, 1); end
    end
    head = sprintf('%d defects', n);
else
    error('flpm:plotBody:input', 'Give a defect set or the output of flpm.fatigueLife with ''RecordHistory''.');
end
nF = numel(F);
k = o.Frame;
if isempty(k), k = nF; end

fig = figure('Color', 'w', 'Visible', o.Visible, 'Position', [100 100 1000 480]);
if exist('theme', 'file') == 2 || exist('theme', 'builtin') == 5
    try, theme(fig, 'light'); catch, end
end
t = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(t);
ax2 = nexttile(t);
G = extent(F, B);

draw(ax1, ax2, F, k, B, G, o.View);
title(t, label(head, F, k));

if ~isempty(o.Animate)
    sel = unique(round(linspace(1, nF, min(nF, o.MaxImages))));
    for j = sel
        draw(ax1, ax2, F, j, B, G, o.View);
        title(t, label(head, F, j));
        drawnow;
        [A, map] = rgb2ind(frame2im(getframe(fig)), 128);
        if j == sel(1)
            imwrite(A, map, o.Animate, 'gif', 'LoopCount', Inf, 'DelayTime', o.Delay);
        else
            imwrite(A, map, o.Animate, 'gif', 'WriteMode', 'append', ...
                'DelayTime', o.Delay * (1 + 14 * (j == sel(end))));
        end
    end
    draw(ax1, ax2, F, k, B, G, o.View);
    title(t, label(head, F, k));
end
end

% -------------------------------------------------------------------------
function s = label(head, F, k)
if numel(F) == 1
    s = head;
else
    s = sprintf('%s,  N = %s cycles,  %d cracks,  largest \\surdarea = %.2f mm', head, ...
        regexprep(sprintf('%.0f', F(k).N), '(\d)(?=(\d{3})+$)', '$1,'), numel(F(k).id), max(F(k).size));
end
end

function G = extent(F, B)
% Fixed drawing limits for all snapshots.
a = F(1);
G.bar = strcmp(B.type, 'roundBar');
G.ax = [min(a.axial), max(a.axial)];
if B.gaugeLength > 0, G.ax = [min(G.ax(1), 0), max(G.ax(2), B.gaugeLength)]; end
if diff(G.ax) <= 0, G.ax = G.ax + [-0.5 0.5]; end
if G.bar
    G.R = B.diameter / 2;
else
    rmax = max(F(end).size) / sqrt(pi);
    G.pos = [min(a.position), max(a.position)] + [-1 1] * max(0.2, 0.5 * rmax);
    G.dep = max(max(a.depth) * 1.2, 2 * rmax);
end
end

function draw(ax1, ax2, F, k, B, G, vw)
f = F(k); a0 = F(1);
th = linspace(0, 2*pi, 60);
r = f.size / sqrt(pi);
[~, kk] = max(f.dK);
[tf, loc] = ismember(f.id, a0.id);
grown = ~tf;
grown(tf) = f.size(tf) > 1.0001 * a0.size(loc(tf));
other = abs(f.axial - f.axial(kk)) > r + r(kk);
col = repmat([0.6 0.6 0.6], numel(r), 1);
col(grown, :) = repmat([0.25 0.45 0.8], nnz(grown), 1);
col(kk, :) = [0.85 0.2 0.15];

% ---- 3D panel -------------------------------------------------------------
cla(ax1); hold(ax1, 'on');
if G.bar
    [cx, cy, cz] = cylinder(G.R, 72);
    cz = G.ax(1) + cz * diff(G.ax);
    surf(ax1, cx, cy, cz, 'FaceColor', [0.5 0.5 0.5], 'FaceAlpha', 0.07, 'EdgeColor', 'none');
    plot3(ax1, cx(1, :), cy(1, :), cz(1, :), '-', 'Color', [0.45 0.45 0.45]);
    plot3(ax1, cx(2, :), cy(2, :), cz(2, :), '-', 'Color', [0.45 0.45 0.45]);
    for i = 1:numel(r)
        [px, py] = discBar(f, i, th, G.R);
        patch(ax1, px, py, f.axial(i) + 0 * px, col(i, :), 'EdgeColor', col(i, :) * 0.7, ...
            'FaceAlpha', 0.75, 'LineWidth', 0.5);
    end
    xlabel(ax1, 'x (mm)'); ylabel(ax1, 'y (mm)'); zlabel(ax1, 'load axis (mm)');
    axis(ax1, 'equal');
    xlim(ax1, [-1 1] * G.R * 1.05); ylim(ax1, [-1 1] * G.R * 1.05); zlim(ax1, G.ax);
else
    patch(ax1, G.pos([1 2 2 1]), G.ax([1 1 2 2]), [0 0 0 0], [0.5 0.5 0.5], ...
        'FaceAlpha', 0.12, 'EdgeColor', [0.45 0.45 0.45]);
    for i = 1:numel(r)
        [ds, dz] = outline(f, i, th);
        px = f.position(i) + ds;
        pz = -max(f.depth(i) + dz, 0);
        patch(ax1, px, f.axial(i) + 0 * px, pz, col(i, :), 'EdgeColor', col(i, :) * 0.7, ...
            'FaceAlpha', 0.75, 'LineWidth', 0.5);
    end
    xlabel(ax1, 'along the surface (mm)'); ylabel(ax1, 'load axis (mm)'); zlabel(ax1, '-depth (mm)');
    axis(ax1, 'equal');
    xlim(ax1, G.pos); ylim(ax1, G.ax); zlim(ax1, [-G.dep 0]);
end
view(ax1, vw); grid(ax1, 'on'); box(ax1, 'on'); hold(ax1, 'off');

% ---- cross-section seen along the load axis -------------------------------
cla(ax2); hold(ax2, 'on');
order = [find(other(:)).', find(~other(:) & (1:numel(r)).' ~= kk).', kk];
for i = order
    if G.bar
        [px, py] = discBar(f, i, th, G.R);
    else
        [ds, dz] = outline(f, i, th);
        px = f.position(i) + ds;
        py = max(f.depth(i) + dz, 0);
    end
    if other(i)
        patch(ax2, px, py, col(i, :), 'FaceAlpha', 0.15, 'EdgeColor', [0.55 0.55 0.55], 'LineStyle', ':');
    else
        patch(ax2, px, py, col(i, :), 'FaceAlpha', 0.6, 'EdgeColor', col(i, :) * 0.7);
    end
end
if G.bar
    plot(ax2, G.R * cos(th), G.R * sin(th), 'k-', 'LineWidth', 1.5);
    axis(ax2, 'equal');
    xlim(ax2, [-1 1] * G.R * 1.05); ylim(ax2, [-1 1] * G.R * 1.05);
    xlabel(ax2, 'x (mm)'); ylabel(ax2, 'y (mm)');
else
    yline(ax2, 0, 'k-', 'LineWidth', 1.5);
    set(ax2, 'YDir', 'reverse');
    axis(ax2, 'equal');
    xlim(ax2, G.pos); ylim(ax2, [-0.04 * G.dep, G.dep]);
    xlabel(ax2, 'along the surface (mm)'); ylabel(ax2, 'depth (mm)');
end
title(ax2, sprintf('section at the governing crack (axial %.2f mm)', f.axial(kk)), 'FontWeight', 'normal');
box(ax2, 'on'); hold(ax2, 'off');
end

function [px, py] = discBar(f, i, th, R)
% Outline of defect i in the cross-section of a round bar, clipped at the surface.
rho = R - f.depth(i);
phi = f.position(i) / R;
[ds, dz] = outline(f, i, th);
px = rho * cos(phi) - ds * sin(phi) - dz * cos(phi);
py = rho * sin(phi) + ds * cos(phi) - dz * sin(phi);
d = hypot(px, py);
out = d > R;
px(out) = px(out) .* R ./ d(out);
py(out) = py(out) .* R ./ d(out);
end

function [ds, dz] = outline(f, i, th)
% Ellipse of defect i: offsets along the surface and in depth.
ar = 1; t = 0;
if isfield(f, 'aspect') && ~isempty(f.aspect), ar = f.aspect(i); t = f.tilt(i) * pi / 180; end
b = f.size(i) / sqrt(pi * ar);
c = ar * b;
ds = c * cos(t) * cos(th) - b * sin(t) * sin(th);
dz = c * sin(t) * cos(th) + b * cos(t) * sin(th);
end
