% Parametri
N = 5000;
mu = 1.0;
lambda = 1e-7;
fprintf('Parameters: N = %d, mu = %.6f, lambda = %.2e\n', N, mu, lambda);

v0 = randn(N,1).^2;
xm = mu + (mu * mu * v0) ./ (2 * lambda); % media intorno alla quale stanno x1​ e x2​

% release 2.0 (versione del paper Michael_et_al_1976)
deltaPrimo = (4 * lambda * mu * v0) + (mu^2 * v0.^2);
sqrtOfDeltaPrimo = sqrt(deltaPrimo);
x1 = xm - (mu / (2 * lambda)) * sqrtOfDeltaPrimo;
x2 = mu^2 ./ x1;
% fine release 2.0

p1 = mu ./ (mu+x1);
y = rand(N,1);

samples = x1;     % scelgo la radice più piccola
x2_mask = (y >= p1);
samples(x2_mask) = x2(x2_mask); % la radice più grande


theo_mean = mu;
theo_var = mu^3 / lambda;
theo_std = sqrt(theo_var);
fprintf('Theoretical: mean = %.6f, var = %.2e, std = %.2e\n', theo_mean, theo_var, theo_std);

sample_mean = sum(samples) / N;

mean_sq_samples = sum(samples .^ 2) / N;
sample_var = mean_sq_samples - sample_mean^2;
sample_std = sqrt(sample_var);
fprintf('Sample: mean = %.6f, var = %.2e, std = %.2e\n', sample_mean, sample_var, sample_std);

mean_error = abs(sample_mean - theo_mean) / theo_mean;
std_error = abs(sample_std - theo_std) / theo_std;
fprintf('Relative errors: mean = %.2e, std = %.2e\n', mean_error, std_error);

