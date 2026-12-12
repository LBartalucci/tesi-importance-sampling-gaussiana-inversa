% Parameters
N = 5000;   
mu = 1.0;
lambda_values = [1e-4, 1e-5, 1e-6, 1e-7];

fprintf('=== IG: Standard VS Importance Sampling ===\n');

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
    [samples_std] = standard_method(N, mu, lambda);
    time_std = toc;
    [mean_std, std_std] = standard_statistics(N, samples_std);
    fprintf('Standard: mean = %.6f, std = %.2e, time = %.4fs\n', mean_std, std_std, time_std);
    
    % Importance sampling 
    tic;
    [samples_imp, weights_imp] = importance_method(N, mu, lambda);
    time_imp = toc;
    [mean_imp, std_imp] = importance_statistics(samples_imp, weights_imp);
    ess = calculate_ess(weights_imp);
    fprintf('Importance: mean = %.6f, std = %.2e, time = %.4fs, ESS = %.1f\n',mean_imp, std_imp, time_imp, ess);
    
    % Calculate relative errors
    mean_error_std = abs(mean_std - theoretical_mean) / theoretical_mean;
    std_error_std = abs(std_std - theoretical_std) / theoretical_std;
    mean_error_imp = abs(mean_imp - theoretical_mean) / theoretical_mean;
    std_error_imp = abs(std_imp - theoretical_std) / theoretical_std;
    
    fprintf('Relative errors - Standard: mean = %.2e, std = %.2e\n', mean_error_std, std_error_std);
    fprintf('Relative errors - Importance: mean = %.2e, std = %.2e\n', mean_error_imp, std_error_imp);
    
    % Store results
    results_table = [results_table; lambda, mean_error_std, std_error_std, mean_error_imp, std_error_imp]; %#ok<AGROW>
    
    fprintf('\n');
end

% Display summary table
fprintf('=== SUMMARY TABLE ===\n');
fprintf('Lambda\t\tStd_MeanErr\tStd_StdErr\tImp_MeanErr\tImp_StdErr\n');
for i = 1:size(results_table, 1)
    fprintf('%.2e\t%.2e\t%.2e\t%.2e\t%.2e\n', results_table(i, :));
end


function [samples] = standard_method(N, mu, lambda)
    % Vectorized generation of all necessary random inputs
    z_all = randn(N, 1);
    r_selection = rand(N, 1);

    chi2_1 = z_all .* z_all;
    
    % Michael_et_al_1976 calculation of y1, y2 (vectorized)
    ym = mu + (mu * mu * chi2_1) / (2 * lambda);
    delta_prime = (4 * lambda * mu * chi2_1) + (mu^2 * chi2_1.^2);
    y2 = ym + (mu / (2 * lambda)) * sqrt(delta_prime);
    y1 = (mu^2) ./ y2;  
        
    % Vectorized calculation of all probabilities for root 1 selection
    p1 = mu ./ (mu + y1);
        
    % Determine y1 selection for all samples
    y1_mask = (r_selection <= p1);
        
    % Pre-assign all samples to y2 (ELSE case)
    samples = y2;
        
    % Overwrite with y1 where the selection condition is true
    samples(y1_mask) = y1(y1_mask);
end


function [samples, weights] = importance_method(N, mu, lambda)
    samples = zeros(N,1); 
    weights = zeros(N,1); 

     % Vectorized generation of all necessary random inputs
    z_all = randn(N, 1);
    r_selection = rand(N, 1);
    
    chi2_1 = z_all .* z_all;
    
    % Michael_et_al_1976 calculation of ym, y1, y2 (vectorized)
    ym = mu + (mu * mu * chi2_1) / (2 * lambda);
    delta_prime = (4 * lambda * mu * chi2_1) + (mu^2 * chi2_1.^2);
    y2 = ym + (mu / (2 * lambda)) * sqrt(delta_prime);
    y1 = (mu^2) ./ y2;  

    % This offers better performance then adaptive importance sampling
    bias_factor = 0.5;
    
    p1_wrong = bias_factor; 
    p2_wrong = 1 - bias_factor;
        
    % Stable (true) probability formula 
    p1_right = mu ./ (mu + y1);
    p2_right = y1 ./ (mu + y1);
        
    % Determine y1 selection for all samples
    y1_mask = (r_selection <= p1_wrong);
        
    % Vectorized calculation of possible weights
    weights_y1 = p1_right ./ p1_wrong; 
    weights_y2 = p2_right ./ p2_wrong;
        
    % Pre-assign samples and weights to y2 (ELSE case)
    samples = y2;
    weights = weights_y2;
        
    % Overwrite with y1 and weights_y1 where condition is true   
    samples(y1_mask) = y1(y1_mask);
    weights(y1_mask) = weights_y1(y1_mask);
    
    % Normalize weights
    weights = weights / sum(weights); 
end

function [i_mean, i_std] = importance_statistics(samples, weights)
    % Weights are normalized: no need to divide by N
    i_mean = sum(weights .* samples);
    
    % VAR(X) = E[X^2] - E[X]^2
    i_var  = sum(weights .* (samples .^ 2)) - i_mean ^ 2;
    i_std  = sqrt(i_var);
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