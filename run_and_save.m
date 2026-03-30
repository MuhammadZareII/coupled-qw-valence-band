% run_and_save.m — run all scripts and save figures to results/figures/

root   = 'c:/Users/zareii/Desktop/Projects/coupled-qw-valence-band';
outdir = fullfile(root, 'results', 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end

close all;

%% --- coupled_qw_tunneling ---
run(fullfile(root, 'src', 'coupled_qw_tunneling.m'));

figs = findall(0, 'Type', 'figure');
for k = 1:length(figs)
    f = figs(k);
    fname = fullfile(root, 'results', 'figures', sprintf('coupled_qw_fig%d.png', f.Number));
    exportgraphics(f, fname, 'Resolution', 150);
    disp(['Saved: ' fname]);
end
close all;

%% --- lk_hamiltonian_evolution ---
run(fullfile(root, 'src', 'lk_hamiltonian_evolution.m'));

figs = findall(0, 'Type', 'figure');
for k = 1:length(figs)
    f = figs(k);
    fname = fullfile(root, 'results', 'figures', sprintf('lk_evolution_fig%d.png', f.Number));
    exportgraphics(f, fname, 'Resolution', 150);
    disp(['Saved: ' fname]);
end
close all;

disp('All figures saved.');
