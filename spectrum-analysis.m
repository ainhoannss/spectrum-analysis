%% E2 – Análisis espectral
% El objetivo de esta actividad es el de analizar una señal multicomponente 
% de 10 segundos de duración mediante métodos paramétricos y en el plano 
% del tiempo-frecuencia.

% Cargar la señal
load('xsint.mat'); 
fs = 100; 
N = length(xsint);
t = (0:N-1)/fs;

% Optimización del Orden (Criterio AIC) 
max_order = 150; % un valor alto porque la señal es compleja
aic_values = zeros(max_order, 1);

for p = 1:max_order
    [ar_coeffs, ruido] = aryule(xsint, p);
    % Cálculo simplificado de AIC
    aic_values(p) = length(xsint)*log(ruido) + 2*p;
end

[~, optimal_p] = min(aic_values);
fprintf('El orden óptimo según AIC es: %d\n', optimal_p);

% --- Estimación del Espectro AR (Método de Yule-Walker) ---
[pxx, f] = pyulear(xsint, optimal_p, 2048, fs);

%% Parámetros de la STFT
window_len = 256;       % Longitud de la ventana (Hamming por defecto)
noverlap = 200;         % Solapamiento alto para suavizar el gráfico
nfft = 2048;            % Puntos de la FFT para resolución en frecuencia

% 1. Calcular el espectrograma obteniendo las matrices de salida
[S, F, T] = spectrogram(xsint, 256, 220, 1024, fs);

% 2. Crear la figura 3D
figure(3);
surf(T, F, 10*log10(abs(S)), 'EdgeColor', 'none'); % Usamos escala logarítmica (dB)

% 3. Configuración de la vista y estética
axis tight; 
view(45, 65); % Ajusta el ángulo de la cámara para ver el relieve
colormap('jet');
colorbar;

% 4. Etiquetas y límites
title('Espectrograma en 3D');
xlabel('Tiempo (s)');
ylabel('Frecuencia (Hz)');
zlabel('Potencia (dB)');
ylim([0 35]); % Centramos en el rango de interés

% Visualización
figure(1);
subplot(2,1,1)
plot(t, xsint); title('Señal Sintética'); xlabel('Tiempo (s)'); ylabel('Amplitud');

subplot(2,1,2)
plot(f, 10*log10(pxx));
title(['Espectro AR (Orden optimizado: ', num2str(optimal_p), ')']);xlabel('Frecuencia (Hz)');ylabel('Densidad Potencia (dB/Hz)');xlim([0 35]);
grid on;


%% 1. Cálculo de la CWT (usando la wavelet de Morse por defecto)
[cfs, frq] = cwt(xsint, fs);

% 2. Visualización 2D (Escalograma estándar)
figure(4);

% 3. Visualización 3D (Relieve de amplitudes)

mesh(t, frq, abs(cfs));
view(-45, 65);

title('Escalograma en 3D');
xlabel('Tiempo (s)');
ylabel('Frecuencia (Hz)');
zlabel('Amplitud');
colormap('jet');
