% Impostazioni globali per font e LaTeX
set(0, 'DefaultAxesFontSize', 14);
set(0, 'DefaultTextInterpreter', 'latex');

x = linspace(0.01, 12, 1000); % Allungato leggermente per far spazio alla legenda
params = [1, 0.2; 1, 1; 1, 3; 3, 0.2; 3, 1];

figure('Color', 'w', 'Name', 'CDF Gaussiana Inversa', 'Position', [100, 100, 800, 600]);
hold on; grid on;
set(gca, 'LineWidth', 1.2, 'GridAlpha', 0.3);
colors = lines(size(params, 1));

for i = 1:size(params, 1)
    m = params(i, 1);
    l = params(i, 2);
    y = cdf('InverseGaussian', x, m, l);
    
    plot(x, y, 'LineWidth', 2.5, 'Color', colors(i, :), ...
        'DisplayName', sprintf('$\\mu=%d, \\lambda=%.1f$', m, l));
end

yline(1, '--k', 'Alpha', 0.4, 'LineWidth', 1.5, 'HandleVisibility', 'off'); 

xlabel('$x$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('$F(x; \mu, \lambda)$', 'Interpreter', 'latex', 'FontSize', 20);

% Legenda ulteriormente ingrandita (FontSize 16)
legend('Location', 'southeast', 'FontSize', 16, 'Interpreter', 'latex');

axis([0 10 0 1.1]); 
hold off;