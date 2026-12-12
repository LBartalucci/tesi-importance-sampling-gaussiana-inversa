% Parametri della simulazione
n = 15000;              
x_min = 0;              
x_max = 5 * pi;         
y_max = 2.5;            

% 1. Funzione Seno Smorzato
f = @(x) exp(-0.15 * x) .* sin(x) + 1.2;

% 2. Generazione punti e identificazione
x = x_min + (x_max - x_min) * rand(n, 1);
y = y_max * rand(n, 1);
sotto = y <= f(x);
sopra = ~sotto;

% --- CREAZIONE GRAFICO ORIZZONTALE CON ASSI "HIGH-READABILITY" ---
figure('Color', 'w', 'Units', 'pixels', 'Position', [100, 100, 1200, 420]);
hold on;

% A. Curva f(x) - Grigio [0.5 0.5 0.5]
x_plot = linspace(x_min, x_max, 1000);
plot(x_plot, f(x_plot), 'Color', [0.5 0.5 0.5], 'LineWidth', 2.5);

% B. Punti (Colori originali richiesti - Alpha 0.4)
scatter(x(sopra), y(sopra), 11, [0.1 0.3 0.6], 'filled', 'MarkerFaceAlpha', 0.4);
scatter(x(sotto), y(sotto), 11, [0.7 0.1 0.1], 'filled', 'MarkerFaceAlpha', 0.4);

% --- OTTIMIZZAZIONE AVANZATA DEGLI ASSI ---
set(gca, ...
    'FontSize', 18, ...                % Numeri degli assi molto grandi
    'LineWidth', 2, ...                % Spessore della cornice del grafico
    'Box', 'on');                      % Cornice completa chiusa

% Label con font maggiorato e grassetto per la stampa
xlabel('x', 'FontSize', 20);
ylabel('f(x)', 'FontSize', 20);

% Limiti e Griglia
xlim([x_min x_max]);
ylim([0 y_max]);
grid on;
set(gca, 'GridLineStyle', ':', 'GridAlpha', 0.2); % Griglia puntinata discreta

hold off;

% CONSIGLIO: Esporta in PDF per mantenere la nitidezza dei testi in tesi
% exportgraphics(gcf, 'MonteCarlo_Tesi_Orizzontale.pdf', 'ContentType', 'vector');