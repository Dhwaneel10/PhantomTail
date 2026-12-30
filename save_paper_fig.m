function save_paper_fig(targetHandle, filename)
fig = ancestor(targetHandle, 'figure');

% 1. Undock so MATLAB actually applies the new window size
fig.WindowStyle = 'normal';
try
    theme(fig, 'light');
catch
end
drawnow;

% 2. Size to fit comfortably on a laptop screen without clipping
axs = findall(fig, 'Type', 'axes');
nAx = numel(axs);
set(fig, 'Color', 'w', 'Units', 'pixels');
if isa(targetHandle, 'matlab.ui.Figure')
    if nAx >= 4
        set(fig, 'Position', [40 60 1200 660]);
    elseif nAx >= 2
        set(fig, 'Position', [40 80 1100 460]);
    else
        set(fig, 'Position', [100 100 720 460]);
    end
end

% 3. Clean axes, fonts, and grids
for k = 1:nAx
    ax = axs(k);
    set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k', ...
        'FontName', 'Times New Roman', 'FontSize', 9.5, 'LineWidth', 0.9);
    set(ax.Title,  'Color', 'k', 'FontSize', 10, 'FontWeight', 'bold');
    set(ax.XLabel, 'Color', 'k', 'FontSize', 9.5);
    set(ax.YLabel, 'Color', 'k', 'FontSize', 9.5);
    grid(ax, 'on');
end

% 4. Clean legends & strip auto-added "data1", "data2" entries
legs = findall(fig, 'Type', 'legend');
for k = 1:numel(legs)
    leg = legs(k);
    try
        leg.AutoUpdate = 'off';
        keep = cellfun(@(s) isempty(regexp(s, '^data\d+$', 'once')), leg.String);
        if any(~keep)
            leg.String = leg.String(keep);
        end
    catch
    end
    set(leg, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', [0.65 0.65 0.65], ...
        'FontName', 'Times New Roman', 'FontSize', 8.5, 'Location', 'best');
end

drawnow;
pause(0.3);

outPath = fullfile('figures', filename);
exportgraphics(targetHandle, outPath, 'ContentType', 'vector', 'BackgroundColor', 'white');
fprintf('Saved -> %s\n', outPath);
end