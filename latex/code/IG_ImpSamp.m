% Parameters
N = 10000;   % number of samples
mu = 1.0;
lambda_values = [1e-5, 1e-10, 1e-50, 1e-100];

results_table = [];

fprintf('=== IG: Standard VS Importance Sampling ===\n');

for i = 1:length(lambda_values)
    lambda = lambda_values(i);
    
    fprintf('--- Lambda = %.2e ---\n', lambda);
    
    % Theoretical values
    theoretical_mean = mu;
    theoretical_std = sqrt(mu^3 / lambda);
    
    fprintf('Parameters: N = %d, mu = %.6f, lambda = %.2e\n', ...
        N, mu, lambda);
    fprintf('Theoretical: mean = %.6f, std = %.2e\n', ...
        theoretical_mean, theoretical_std);
    
    % Standard 
    tic;
    [samples_std] = standard_method(N, mu, lambda);
    time_std = toc;
    [mean_std, std_std] = standard_statistics(N, samples_std);
    fprintf('Standard: mean = %.6f, std = %.2e, time = %.4fs\n', ...
        mean_std, std_std, time_std);
    
    % Importance sampling 
    tic;
    [samples_imp, weights_imp] = importance_method(N, mu, lambda);
    time_imp = toc;
    [mean_imp, std_imp] = importance_statistics(samples_imp, weights_imp);
    ess = calculate_ess(weights_imp);
    fprintf(['Importance: mean = %.6f, std = %.2e, time = %.4fs, ' ...
        'ESS = %.1f\n'],mean_imp, std_imp, time_imp, ess);
    
    % Compute relative errors
    mean_err_std = abs(mean_std - theoretical_mean) / theoretical_mean;
    std_err_std = abs(std_std - theoretical_std) / theoretical_std;
    mean_err_imp = abs(mean_imp - theoretical_mean) / theoretical_mean;
    std_err_imp = abs(std_imp - theoretical_std) / theoretical_std;
    
    fprintf('Relative errors - Standard: mean = %.2e, std = %.2e\n', ...
        mean_err_std, std_err_std);
    fprintf('Relative errors - Importance: mean = %.2e, std = %.2e\n', ...
        mean_err_imp, std_err_imp);
    
    % Store results
    results_table = [results_table; ...
        lambda, mean_err_std, std_err_std, mean_err_imp, std_err_imp];
    
    fprintf('\n');
end

% Display summary table
fprintf('=== SUMMARY TABLE ===\n');
fprintf('Lambda\t\tStd_MeanErr\tStd_StdErr\tImp_MeanErr\tImp_StdErr\n');
for i = 1:size(results_table, 1)
    fprintf('%.2e\t%.2e\t%.2e\t%.2e\t%.2e\n', results_table(i, :));
end



function [samples] = standard_method(N, mu, lambda)
samples = zeros(N,1);

for i = 1:N
    z = randn();
    v = z^2;

    % Paper Michael_et_al_1976 version
    ym = mu + (mu * mu * v) / (2 * lambda); 
    delta = 4*lambda*mu*v + (mu^2 * v^2);
    y2 = ym + (mu / (2 * lambda)) * sqrt(delta);
    y1 = (mu^2) / y2;   
    
    % Standard root selection probability (unbalanced for small lambda)
    if rand() <= mu/(mu + y1)
        samples(i) = y1;
    else
        samples(i) = y2;
    end
end
end


function [s_mean, s_std] = standard_statistics(N, samples)
s_mean = sum(samples) / N;

% VAR(X) = E[X^2] - E[X]^2
s_m2 = sum(samples .^ 2) / N;
s_var = s_m2 - s_mean^2;
s_std  = sqrt(s_var);
end



function [samples, weights] = importance_method(N, mu, lambda)
samples = zeros(N,1);
weights = zeros(N,1);

% Importance probabilities for root selection (balanced)
p1_wrong = 0.5; 
p2_wrong = 1 - p1_wrong;

for i = 1:N
    z = randn();
    v = z^2;

    % Paper Michael_et_al_1976 version
    ym = mu + (mu * mu * v) / (2 * lambda); 
    delta = 4*lambda*mu*v + (mu^2 * v^2);
    y2 = ym + (mu / (2 * lambda)) * sqrt(delta);
    y1 = (mu^2) / y2; 
    
    % Stable probability formula
    p1_right = mu / (mu + y1);
    p2_right = y1 / (mu + y1); 

    if rand() <= p1_wrong
        selected_root = y1;
        w = p1_right / p1_wrong; 
    else
        selected_root = y2;
        w = p2_right / p2_wrong; 
    end
    
    samples(i) = selected_root;
    weights(i) = w;
end

% Normalize weights for numerical stability
weights = weights / sum(weights); 
end


function [i_mean, i_std] = importance_statistics(samples, weights)
i_mean = sum(weights .* samples);

% VAR(X) = E[X^2] - E[X]^2
i_m2 = sum(weights .* (samples .^ 2));
i_var  = i_m2 - i_mean^2;
i_std  = sqrt(i_var);
end


function effective_sample_size = calculate_ess(weights)
% Normalized weights formula for ESS
sum_weights_sq = sum(weights .^ 2);
effective_sample_size = 1 / sum_weights_sq;
end