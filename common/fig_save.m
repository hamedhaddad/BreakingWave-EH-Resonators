function fig_save(f, name, outDir)
%FIG_SAVE  Save the figure as vector PDF (and a PNG preview) in outDir.
if nargin < 3, outDir = 'figures'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end
exportgraphics(f, fullfile(outDir, [name '.pdf']), 'ContentType', 'vector');
exportgraphics(f, fullfile(outDir, [name '.png']), 'Resolution', 200);
close(f);
end
