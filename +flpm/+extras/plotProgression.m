function fig = plotProgression(out, varargin)
%FLPM.PLOTPROGRESSION  Show how the cracks grow, interact and link up.
%
%   r   = flpm.fatigueLife(dSigma, defects, mat, flpm.options('RecordHistory', true));
%   fig = flpm.extras.plotProgression(r)
%   fig = flpm.extras.plotProgression(r, 'Frames', 5, 'Window', [s0 s1 z0 z1])
%   flpm.extras.plotProgression(r, 'Animate', 'progression.gif')
%
%   Left: the fracture plane (normal to the load), position along the
%   surface against depth below it, with the free surface at depth 0. Each
%   crack is the disc of its sqrt(area), radius sqrt(area/pi), seen along
%   the load axis (axial offsets are not shown). Outlines show the cracks at
%   the selected moments, light to dark in time; the last of them is
%   filled: the crack of largest dK in red, other cracks that have grown
%   in blue, dormant defects in grey. Defects in other planes
%   along the load axis (axial distance from the red crack above the sum
%   of the radii, so no link-up with it) are dotted. Discs cut by the surface
%   are clipped at depth 0. By default the moments cover the interaction
%   stage: until the largest crack is 4 times its initial size, or up to
%   the first link-up if that is later; the long-crack stage that follows
%   is in the right panel. Right: the largest crack against cycles (log
%   scale), with the shown moments marked and link-ups as dotted lines.
%
%   Name-value pairs
%     'Frames'   number of moments to show, or indices into r.frames.
%                Default: start, every link-up and the end of the
%                interaction stage, plus evenly spaced moments, 6 in all
%     'Window'   [s0 s1 z0 z1] (mm) of the left panel. Default: around the
%                governing crack at the end of the interaction stage and
%                the defects it absorbed (other growing cracks may lie
%                outside; pass a window to see them)
%     'Animate'  GIF file: the moments in turn (at most 'MaxImages', most
%                of them in the interaction stage), the left panel at that
%                moment and the right panel up to its cycles
%     'MaxImages' images in the GIF                                    [60]
%     'MaxSize'  stop the GIF once the largest sqrt(area) exceeds this
%                (mm), e.g. about the specimen radius, since the
%                half-space has no specimen boundary                   [Inf]
%     'Delay'    seconds per GIF image                                [0.15]
%     'Visible'  figure visibility, 'on' or 'off'                       ['on']
%
%   See also flpm.fatigueLife, flpm.options.

ip = inputParser;
ip.FunctionName = 'flpm.extras.plotProgression';
ip.addParameter('Frames', []);
ip.addParameter('Window', []);
ip.addParameter('Animate', '');
ip.addParameter('Delay', 0.15);
ip.addParameter('MaxImages', 60);
ip.addParameter('MaxSize', Inf);
ip.addParameter('Visible', 'on');
ip.parse(varargin{:});
o = ip.Results;
if ~isfield(out, 'frames') || isempty(out.frames)
    error('flpm:plotProgression:noFrames', ...
        'Run flpm.fatigueLife with flpm.options(''RecordHistory'', true).');
end
F = out.frames;
n = numel(F);
link = find(arrayfun(@(k) numel(F(k).id) < numel(F(k-1).id), 2:n)) + 1;
am = arrayfun(@(f) max(f.size), F);
stage = find(am <= 4 * am(1), 1, 'last');
if ~isempty(link), stage = max(stage, link(1)); end

% moments to show
if isempty(o.Frames) || isscalar(o.Frames)
    m = 6;
    if isscalar(o.Frames), m = o.Frames; end
    key = unique([1, link(link <= stage), stage]);
    if numel(key) > m
        key = key(unique(round(linspace(1, numel(key), m))));
    end
    extra = round(linspace(1, stage, m));
    k = unique([key, extra(~ismember(extra, key))]);
    while numel(k) > m
        free = find(~ismember(k, key));
        [~, j] = min(diff(k(free)));
        if isempty(j), break, end
        k(free(j + 1)) = [];
    end
    sel = k;
else
    sel = unique(o.Frames(:).');
end
sel = sel(sel >= 1 & sel <= n);

win = o.Window;
if isempty(win), win = defaultWindow(F(1), F(stage)); end

fig = figure('Color', 'w', 'Visible', o.Visible, 'Position', [100 100 1000 420]);
if exist('theme', 'file') == 2 || exist('theme', 'builtin') == 5
    try, theme(fig, 'light'); catch, end
end
t = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(t);
ax2 = nexttile(t);
cmap = shades(numel(sel));

drawPlane(ax1, F, sel, cmap, win);
drawCurve(ax2, out, F, sel, link, cmap, numel(F));
title(t, sprintf('\\Delta\\sigma = %.0f MPa: %s', out.stress, outcome(out)));

if ~isempty(o.Animate)
    nA = find(am <= o.MaxSize, 1, 'last');     % last snapshot to animate
    nA = max(nA, stage);
    late = min(10, floor(o.MaxImages / 4));
    early = round(linspace(1, stage, min(stage, o.MaxImages - late)));
    for j = unique([early, round(linspace(stage, nA, late + 1))])
        drawPlane(ax1, F, unique([1 j]), [0.75 0.82 0.95; 0.1 0.25 0.55], follow(win, F(j)));
        drawCurve(ax2, out, F, j, link(link <= j), [0.85 0.2 0.15], j);
        title(t, sprintf('\\Delta\\sigma = %.0f MPa,  N = %s cycles,  %d cracks', ...
            out.stress, groupedInt(F(j).N), numel(F(j).id)));
        drawnow;
        im = frame2im(getframe(fig));
        [A, map] = rgb2ind(im, 128);
        if j == 1
            imwrite(A, map, o.Animate, 'gif', 'LoopCount', Inf, 'DelayTime', o.Delay);
        else
            imwrite(A, map, o.Animate, 'gif', 'WriteMode', 'append', ...
                'DelayTime', o.Delay * (1 + 14 * (j == nA)));
        end
    end
    % leave the static figure in place
    title(t, sprintf('\\Delta\\sigma = %.0f MPa: %s', out.stress, outcome(out)));
    drawPlane(ax1, F, sel, cmap, win);
    drawCurve(ax2, out, F, sel, link, cmap, numel(F));
end
end

% -------------------------------------------------------------------------
function drawPlane(ax, F, sel, cmap, win)
cla(ax); hold(ax, 'on');
th = linspace(0, 2*pi, 90);
last = F(sel(end));
[~, kk] = max(last.dK);
% defects in other planes: their axial distance from the governing crack
% exceeds the sum of the radii, so they cannot link up with it; drawn
% dotted, without fill
r = last.size / sqrt(pi);
other = abs(last.axial - last.axial(kk)) > r + r(kk);
% fill: red the governing crack, blue cracks that have grown, grey
% dormant defects (dK below the onset threshold, or arrested at once);
% defects in other planes are paler, with a dotted edge
a0 = F(1);
[tf, loc] = ismember(last.id, a0.id);
grown = ~tf;
grown(tf) = last.size(tf) > 1.0001 * a0.size(loc(tf));
for i = 1:numel(last.size)
    [x, y] = disc(last, i, th);
    col = [0.75 0.75 0.75];
    if grown(i), col = [0.45 0.6 0.85]; end
    if i == kk, col = [0.85 0.2 0.15]; end
    if other(i)
        patch(ax, x, y, col, 'EdgeColor', [0.55 0.55 0.55], 'LineStyle', ':', 'FaceAlpha', 0.2);
    else
        patch(ax, x, y, col, 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    end
end
% outlines of the selected moments (in-plane defects only)
keep = last.id(~other);
for j = 1:numel(sel)
    f = F(sel(j));
    for i = find(ismember(f.id, keep) | ~ismember(f.id, last.id)).'
        [x, y] = disc(f, i, th);
        plot(ax, x, y, '-', 'Color', cmap(j, :), 'LineWidth', 1);
    end
end
yline(ax, 0, 'k-', 'LineWidth', 1.5);
text(ax, win(1), 0, ' free surface', 'VerticalAlignment', 'bottom', 'FontSize', 8);
lbl = 'grey: dormant, blue: growing ';
if any(other), lbl = [lbl ', dotted: other planes ']; end
text(ax, win(2), win(4), lbl, 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
set(ax, 'YDir', 'reverse');
axis(ax, 'equal');
xlim(ax, win(1:2)); ylim(ax, [min(win(3), -0.04 * diff(win(3:4))) win(4)]);
xlabel(ax, 'position along the surface (mm)');
ylabel(ax, 'depth below the surface (mm)');
box(ax, 'on'); hold(ax, 'off');
end

function w = follow(win, f)
% enlarge the window so that the governing crack of snapshot f stays in view
[~, k] = max(f.dK);
R = 1.15 * f.size(k) / sqrt(pi);
w = [min(win(1), f.position(k) - R), max(win(2), f.position(k) + R), ...
     win(3), max(win(4), f.depth(k) + R)];
end

function [x, y] = disc(f, i, th)
ar = 1; t = 0;
if isfield(f, 'aspect') && ~isempty(f.aspect), ar = f.aspect(i); t = f.tilt(i) * pi / 180; end
b = f.size(i) / sqrt(pi * ar);
c = ar * b;
x = f.position(i) + c * cos(t) * cos(th) - b * sin(t) * sin(th);
y = max(f.depth(i) + c * sin(t) * cos(th) + b * cos(t) * sin(th), 0);
end

function drawCurve(ax, out, F, sel, link, cmap, upto)
cla(ax); hold(ax, 'on');
Nf = [F.N];
am = arrayfun(@(f) max(f.size), F);
set(ax, 'YScale', 'log');
if isfield(out, 'history') && ~isempty(out.history.N)
    Nh = [0; out.history.N];
    ah = [am(1); out.history.aMax];
else
    Nh = Nf(:); ah = am(:);
end
keep = Nh <= Nf(upto);
if upto < numel(F)                       % animation: whole curve faint
    plot(ax, Nh, ah * 1e3, '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 1.2);
end
plot(ax, Nh(keep), ah(keep) * 1e3, 'k-', 'LineWidth', 1.2);
ylim(ax, [min(ah) max(ah)] .* [0.9 1.1] * 1e3);
for L = link(:).'
    xline(ax, Nf(L), ':', 'Color', [0.4 0.4 0.4]);
end
for j = 1:numel(sel)
    plot(ax, Nf(sel(j)), am(sel(j)) * 1e3, 'o', 'MarkerFaceColor', cmap(j, :), ...
        'MarkerEdgeColor', 'k', 'MarkerSize', 6);
end
xlabel(ax, 'cycles N');
ylabel(ax, 'largest \surdarea (\mum)');
if Nf(end) > 0, xlim(ax, [0 1.02 * Nf(end)]); end
grid(ax, 'on'); box(ax, 'on'); hold(ax, 'off');
end

function s = groupedInt(x)
s = sprintf('%.0f', x);
s = regexprep(s, '(\d)(?=(\d{3})+$)', '$1,');
end

function win = defaultWindow(a, b)
% around the governing crack (largest dK) of snapshot b and the original
% defects it has absorbed, with a margin of its radius
[~, k] = max(b.dK);
R = b.size(k) / sqrt(pi);
in = hypot(a.position - b.position(k), a.depth - b.depth(k)) <= R;
r = [R; a.size(in) / sqrt(pi)];
s = [b.position(k); a.position(in)];
z = [b.depth(k); a.depth(in)];
lo = [min(s - r), max(min(z - r), 0)];
hi = [max(s + r), max(z + r)];
pad = max(R, 0.25 * max(hi - lo));
win = [lo(1) - pad, hi(1) + pad, max(lo(2) - pad, 0), hi(2) + pad];
end

function c = shades(m)
% light to dark blue
c = [linspace(0.75, 0.05, m)', linspace(0.82, 0.2, m)', linspace(0.95, 0.5, m)'];
end

function s = outcome(out)
switch out.status
    case 'Kc',       s = sprintf('failure (K_{max} = K_{IC}) at N = %.3g', out.N);
    case 'netSection', s = sprintf('failure (net section) at N = %.3g', out.N);
    case 'arrest',   s = 'all cracks arrested (run-out)';
    case 'noGrowth', s = 'no crack grows';
    otherwise,       s = 'run-out';
end
end
