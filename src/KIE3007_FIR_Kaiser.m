%% KIE3007 Digital Signal Processing - Universiti Malaya (S1 2024/2025)
%  Projet : identification d'un bruit haute fréquence et filtrage FIR passe-bas
%           conçu à la main par la méthode de la fenêtre de Kaiser.
%  Auteur : Nicolas Chaudemanche
%
%  Étapes réalisées par ce script (en une seule exécution) :
%    1. Lecture du signal original (Son.m4a) et du signal bruité fourni par le professeur
%    2. Tracé des deux signaux dans le domaine temporel et fréquentiel
%    3. Calcul de la réponse impulsionnelle FIR (sinc idéal x fenêtre de Kaiser,
%       sans utiliser la fonction kaiser() de MATLAB, interdite par le sujet)
%    4. Filtrage par convolution, tracés avant / après filtrage
%    5. Spectrogramme (mesh, fenêtres de 1000 échantillons, vue de dessus)
%    6. Écoute et sauvegarde du signal filtré (23102273_filtered.wav)
%
%  Les fichiers audio sont lus et écrits dans le dossier ../data

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
dataDir = fullfile(scriptDir, '..', 'data');

% Charger le signal original
[y, Fs] = audioread(fullfile(dataDir, 'Son.m4a'));
y = y(:,1); % Si stéréo, prendre un seul canal

% Charger le signal bruité
[ybruit, Fsbruit] = audioread(fullfile(dataDir, '23102273_noisy.wav'));
ybruit = ybruit(:,1); % Si stéréo, prendre un seul canal


% Paramètres temporels
N = length(y); % Taille du signal original
T = 1 / Fs; % Période d'échantillonnage
t = (0:N-1) * T; % Axe temporel pour le signal original

% Taille du signal bruité
Nbruit = length(ybruit);
tbruit = (0:Nbruit-1) * T; % Axe temporel pour le signal bruité

% Calcul des FFT
Y = fft(y); % FFT du signal original
Ybruit = fft(ybruit); % FFT du signal bruité

% Axe des fréquences
f = (0:N-1) * (Fs / N); % Fréquences pour le signal original
fbruit = (0:Nbruit-1) * (Fs / Nbruit); % Fréquences pour le signal bruité

% Magnitudes
magnitude = abs(Y); % Magnitude FFT du signal original
magnitudebruit = abs(Ybruit); % Magnitude FFT du signal bruité

% Tracés des signaux
figure;

% Domaine temporel : Signal original
subplot(2,2,1);
plot(t, y);
xlabel('Time (s)');
ylabel('Amplitude');
title('Original Signal (Time Domain)');
grid on;

% Domaine temporel : Signal bruité
subplot(2,2,2);
plot(tbruit, ybruit);
xlabel('Time (s)');
ylabel('Amplitude');
title('Noisy Signal (Time Domain)');
grid on;

% Domaine fréquentiel : Signal original
subplot(2,2,3);
plot(f(1:floor(N/2)), magnitude(1:floor(N/2))); % Fréquences positives uniquement
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Original Signal (Frequency Domain)');
grid on;

% Domaine fréquentiel : Signal bruité
subplot(2,2,4);
plot(fbruit(1:floor(Nbruit/2)), magnitudebruit(1:floor(Nbruit/2))); % Fréquences positives
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Noisy Signal (Frequency Domain)');
grid on;

% Définir une fonction sinc manuelle
sinc_manual = @(x) ones(size(x)) .* (x == 0) + (sin(pi * x) ./ (pi * x)) .* (x ~= 0);

% Paramètres
Fs = 48000; % Fréquence d'échantillonnage
fp = 7800; % Fréquence de passage (Hz)
fs = 1.18e4; % Fréquence d'arrêt (Hz)
delta = 0.0012; % Tolérance
fc = (fp + fs) / 2; % Fréquence de coupure (Hz)
Df = fs - fp; % Largeur de transition (Hz)

% Calcul de l'atténuation en dB
A = -20 * log10(delta); % Atténuation
if A > 50
    beta = 0.1102 * (A - 8.7);
elseif A >= 21
    beta = 0.5842 * (A - 21)^0.4 + 0.07886 * (A - 21);
else
    beta = 0;
end

% Calcul de l'ordre du filtre
M = ceil((A - 8) / (2.285 * (2 * pi * Df / Fs)));

% Création de l'axe des échantillons
n = -(M/2):(M/2);

% Réponse impulsionnelle idéale (h_d[n])
hd = (2 * fc / Fs) * sinc_manual(2 * fc * n / Fs);

% Fenêtre de Kaiser
I0 = @(x) besseli(0, x); % Fonction de Bessel de premier type
kaiser_window = I0(beta * sqrt(1 - (2 * n / M).^2)) / I0(beta);

% Réponse impulsionnelle finale (h[n])
h = hd .* kaiser_window;

% Calcul manuel de la réponse fréquentielle avec la FFT
N_fft = 1024; % Nombre de points pour la FFT
H = fft(h, N_fft); % FFT de la réponse impulsionnelle
f = (0:N_fft-1) * (Fs / N_fft); % Axe des fréquences

t=n/Fs ;
figure;

subplot(3,1,1);
stem(t, h); 
xlabel('Time (s)'); 
ylabel('Amplitude'); 
title('Impulse Response in Time Domain'); 
grid on;

subplot(3,1,2);
plot(f(1:N_fft/2), 20*log10(abs(H(1:N_fft/2))));
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
title('Impulse Response in Frequency Domain (Log Scaled)(Optional)');
grid on;

subplot(3,1,3); 
plot(f(1:N_fft/2), angle(H(1:N_fft/2))); 
xlabel('Frequency (Hz)'); 
ylabel('Phase (radians)'); 
title('Impulse Response in Frequency Domain'); 
grid on;

% Appliquer la convolution pour filtrer le signal bruité avec la réponse impulsionnelle 'h'
y_filt = conv(ybruit, h, 'same');  % 'same' pour obtenir une longueur comparable

% Tracé des signaux dans le domaine temporel
t = (0:length(ybruit)-1) / Fs;            % Axe temporel du signal bruité
t_filt = (0:length(y_filt)-1) / Fs;       % Axe temporel du signal filtré


% Tracé des signaux dans le domaine fréquentiel
N = length(ybruit);
N_filt = length(y_filt);
f = (0:N-1) * (Fs / N);                  % Axe fréquentiel pour le signal bruité
f_filt = (0:N_filt-1) * (Fs / N_filt);   % Axe fréquentiel pour le signal filtré

Y_bruit = fft(ybruit);
Y_filt = fft(y_filt);

figure;
plot(f_filt(1:N_filt/2), 20*log10(abs(Y_filt(1:N_filt/2))));
title('Filtered Signal Specter (show the impact of the Impulse Response)(Mag/Freq)(Log Scaled) - (Optional)');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');

figure;
subplot(2, 1, 1);
plot(t, ybruit);
title('Noisy Signal in Time Domain');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(2, 1, 2);
plot(t_filt, y_filt);
title('Filtered Signal in Time Domain');
xlabel('Time (s)');
ylabel('Amplitude');


figure;
subplot(2, 1, 1);
plot(f(1:N/2), abs(Y_bruit(1:N/2)));
title('Noisy Signal Specter in Frequency Domain');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');

subplot(2, 1, 2);
plot(f_filt(1:N_filt/2), abs(Y_filt(1:N_filt/2)));
title('Filtered Signal Specter in Frequency Domain');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');

% Paramètres
window_size = 1000; % Taille de la fenêtre en échantillons
overlap = 0; % Pas de recouvrement
N = length(ybruit); % Longueur totale du signal
num_windows = floor(N / window_size); % Nombre de fenêtres
f = (0:window_size-1) * (Fsbruit / window_size); % Axe fréquentiel

% Calcul de la FFT par fenêtre
magnitude_matrix = zeros(num_windows, window_size); % Initialiser la matrice
for i = 1:num_windows
    % Extraire une fenêtre du signal
    start_idx = (i-1) * window_size + 1;
    end_idx = start_idx + window_size - 1;
    segment = ybruit(start_idx:end_idx);
    
    % Calcul de la FFT
    Y_segment = fft(segment);
    magnitude_matrix(i, :) = abs(Y_segment);
end

% Création des axes pour le tracé
t = (0:num_windows-1) * (window_size / Fsbruit); % Temps (en secondes)

% Tracé 3D avec mesh
figure;
mesh(f, t, magnitude_matrix);
xlabel('Frequency (Hz)');
ylabel('Time (s)');
zlabel('Magnitude');
title('Magnitude vs Frequency vs Time');
view(0, 90); % Vue en 2D (z-axis point of view)
colorbar; % Ajouter une échelle de couleurs
grid on; 

sound(y_filt, Fs);

audiowrite(fullfile(dataDir, '23102273_filtered.wav'), y_filt, Fs);
