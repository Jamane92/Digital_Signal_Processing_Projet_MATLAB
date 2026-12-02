%% Export des figures du projet pour le README GitHub
%  Lance KIE3007_FIR_Kaiser.m sans jouer de son, puis enregistre chaque figure
%  en PNG dans ../media/figures. Le fichier filtré est écrit dans ../data.

exportDir_ = fileparts(mfilename('fullpath'));
if isempty(exportDir_), exportDir_ = pwd; end
addpath(fullfile(exportDir_, 'tools_nosound'), '-begin');
close all;

run(fullfile(exportDir_, 'KIE3007_FIR_Kaiser.m'));

% Figure supplémentaire : zoom sur l'apparition du bruit (fréquence d'arrêt)
figure;
plot(fbruit, magnitudebruit);
xlim([11700 11900]);
xlabel('Frequency (Hz)'); ylabel('Magnitude');
title('Noisy Signal - Zoom on the noise onset (f_{stop})');
grid on;

noms_ = {'01_signaux_original_bruite', '02_reponse_impulsionnelle', ...
         '03_spectre_filtre_dB', '04_temps_avant_apres', ...
         '05_frequence_avant_apres', '06_spectrogramme_3d', ...
         '07_zoom_frequence_arret'};
outDir_ = fullfile(exportDir_, '..', 'media', 'figures');
if ~exist(outDir_, 'dir'), mkdir(outDir_); end

figs_ = findobj('Type', 'figure');
[~, ordre_] = sort([figs_.Number]);
figs_ = figs_(ordre_);
for k_ = 1:numel(figs_)
    set(figs_(k_), 'Position', [100 100 1400 800]);
    drawnow;
    if k_ <= numel(noms_), nom_ = noms_{k_}; else, nom_ = sprintf('figure_%02d', k_); end
    if strcmp(nom_, '06_spectrogramme_3d'), view(findobj(figs_(k_), 'Type', 'axes'), 3); end  % vue en perspective pour le README
    exportgraphics(figs_(k_), fullfile(outDir_, [nom_ '.png']), 'Resolution', 150);
end

rmpath(fullfile(exportDir_, 'tools_nosound'));
disp(['Export terminé : ' num2str(numel(figs_)) ' figures dans ' outDir_]);
