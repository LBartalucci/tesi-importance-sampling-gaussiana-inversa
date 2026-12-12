% Same code as 'IG_sampling_comparison' with some tweaks for evaluating
% root split in standard and importance sampling

% Parameters
N = 5000;   
mu = 1.0;
lambda_values = [1e-7];

% write something

results_table = [];

for i = 1:length(lambda_values)
    lambda = lambda_values(i);
    
    fprintf('--- Lambda = %.2e ---\n', lambda);
    
    % Theoretical values
    theoretical_mean = mu;
    theoretical_std = sqrt(mu^3 / lambda);
    
    fprintf('Parameters: N = %d, mu = %.6f, lambda = %.2e\n', N, mu, lambda);
    fprintf('Theoretical: mean = %.6f, std = %.2e\n', theoretical_mean, theoretical_std);
    
    % Standard sampling
    tic;
    [samples_std, root_chosen_std] = standard_method(N, mu, lambda);
    time_std = toc;
    [mean_std, std_std] = standard_statistics(N, samples_std);
    fprintf('Standard: mean = %.6f, std = %.2e, time = %.4fs\n', mean_std, std_std, time_std);
    
    % Importance sampling 
    tic;
    [samples_imp, weights_imp, root_chosen_imp] = importance_sampling_method(N, mu, lambda);
    time_imp = toc;
    [mean_imp, std_imp] = importance_statistics(samples_imp, weights_imp);
    ess = calculate_ess(weights_imp);
    fprintf('Importance: mean = %.6f, std = %.2e, time = %.4fs, ESS = %.1f\n',mean_imp, std_imp, time_imp, ess);
    
    % Compute root split
    y1_samples_std = sum(root_chosen_std == 1);
    y2_samples_std = N - y1_samples_std;
    fprintf('Roots split - Standard: y1 = %d, y2 = %d\n', y1_samples_std, y2_samples_std); 
    y1_samples_imp = sum(root_chosen_imp == 1);
    y2_samples_imp = N - y1_samples_imp;
    fprintf('Roots split - Importance: y1 = %d, y2 = %d\n', y1_samples_imp, y2_samples_imp); 
    
    % Calculate relative errors
    mean_error_std = abs(mean_std - theoretical_mean) / theoretical_mean;
    std_error_std = abs(std_std - theoretical_std) / theoretical_std;
    mean_error_imp = abs(mean_imp - theoretical_mean) / theoretical_mean;
    std_error_imp = abs(std_imp - theoretical_std) / theoretical_std;
    
    fprintf('Relative errors - Standard: mean = %.2e, std = %.2e\n', mean_error_std, std_error_std);
    fprintf('Relative errors - Importance: mean = %.2e, std = %.2e\n', mean_error_imp, std_error_imp);
    
    % Store results
    results_table = [results_table; lambda, mean_error_std, std_error_std, mean_error_imp, std_error_imp];
    
    fprintf('\n');
end

% Display summary table
fprintf('=== SUMMARY TABLE ===\n');
fprintf('Lambda\t\tStd_MeanErr\tStd_StdErr\tImp_MeanErr\tImp_StdErr\n');
for i = 1:size(results_table, 1)
    fprintf('%.2e\t%.2e\t%.2e\t%.2e\t%.2e\n', results_table(i, :));
end



function [samples, root_chosen] = standard_method(N, mu, lambda)
samples = zeros(N,1);
root_chosen = zeros(N,1);

for i = 1:N
    z = randn(); 
    chi2_1 = z * z;

    a  = (mu * chi2_1) / (2*lambda);
    y1 = mu / (1 + a + sqrt(a*(a+2)));
    y2 = (mu^2) / y1;  
    
    if rand() <= mu/(mu + y1)
        samples(i) = y1;
        root_chosen(i) = 1;
    else
        samples(i) = y2;
        root_chosen(i) = 2;
    end
end
end


function [samples, weights, root_chosen] = importance_sampling_method(N, mu, lambda)
samples = zeros(N,1);
weights = zeros(N,1);
root_chosen = zeros(N,1);

% This offers better performance then adaptive importance sampling
bias_factor = 0.5;

p1_wrong = bias_factor; 
p2_wrong = 1 - bias_factor;

for i = 1:N
    z = randn(); 
    chi2_1 = z*z;
    
    a  = (mu * chi2_1) / (2 * lambda);

    if a > 1e8
        % Numerically stable approximation for huge 'a'
        y1 = mu / (2 * (1 + a)); 
    else
        % Original formula, accurate for small 'a'
        y1 = mu / (1 + a + sqrt(a*(a+2)));
    end

    y2 = (mu^2) / y1; 
    
    % Stable probability formula
    p1_right = mu / (mu + y1);
    p2_right = y1 / (mu + y1);

    if rand() <= p1_wrong
        selected_root = y1;
        w = p1_right / p1_wrong;  
        root_chosen(i) = 1;
    else
        selected_root = y2;
        w = p2_right / p2_wrong; 
        root_chosen(i) = 2;
    end
    
    samples(i) = selected_root;
    weights(i) = w;
end

% Normalize weights
weights = weights / sum(weights); 
end


function [w_mean, w_std] = importance_statistics(samples, weights)
% Weights are normalized: don't need to divide by N
w_mean = sum(weights .* samples);

% VAR(X) = E[X^2] - E[X]^2
w_var  = sum(weights .* (samples .^ 2)) - w_mean ^ 2;
w_std  = sqrt(w_var);
end


function effective_sample_size = calculate_ess(weights)
sum_weights_sq = sum(weights .^ 2);
effective_sample_size = 1 / sum_weights_sq;
end


function [s_mean, s_std] = standard_statistics(N, samples)
s_mean = sum(samples) / N;

% VAR(X) = E[X^2] - E[X]^2
mean_sq_samples = sum(samples .^ 2) / N;
s_var = mean_sq_samples - s_mean ^ 2;
s_std  = sqrt(s_var);
end



