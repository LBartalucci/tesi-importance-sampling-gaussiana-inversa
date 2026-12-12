% Parameters
N = 1e5; % number of samples
mu1 = -1;
mu2 = 1e9; 
sigma = 1;

% Original mixture weights
w_original = [1 - 1e-9, 1e-9];

% Importance mixture weights (more balanced)
w_importance = [0.5, 0.5];

samples_imp = zeros(N, 1);
samples_std = zeros(N, 1);
component_chosen_imp = zeros(N,1);
component_chosen_std = zeros(N,1);
weights = zeros(N, 1);

for i = 1:N
    % Sample from standard distribution (unbalanced mixture)
    if rand < w_original(1)
        samples_std(i) = mu1 + sigma * randn;
        component_chosen_std(i) = 1; 
    else
        samples_std(i) = mu2 + sigma * randn;
        component_chosen_std(i) = 2;
    end

    % Sample from importance distribution (balanced mixture)
    if rand < w_importance(1)
        samples_imp(i) = mu1 + sigma * randn;
        component_chosen_imp(i) = 1; 
    else
        samples_imp(i) = mu2 + sigma * randn;
        component_chosen_imp(i) = 2;
    end
   
    % Compute original probability density f(x)
    f_x = w_original(1)*normpdf(samples_imp(i), mu1, sigma) + ...
          w_original(2)*normpdf(samples_imp(i), mu2, sigma);
      
    % Compute importance distribution probability density g(x)
    g_x = w_importance(1)*normpdf(samples_imp(i), mu1, sigma) + ...
          w_importance(2)*normpdf(samples_imp(i), mu2, sigma);
    
    % Importance weight
    weights(i) = f_x / g_x;
end

% Compute theoretical moments using formulas for mixture distribution
mu_theoretical = w_original(1)*mu1 + w_original(2)*mu2;
disp(['Theoretical mean: ', num2str(mu_theoretical)]);

% VAR(X) = E[X^2] - E[X]^2
m2_theoretical = w_original(1)*(sigma^2 + mu1^2) + ...
                 w_original(2)*(sigma^2 + mu2^2);
var_theoretical = m2_theoretical - mu_theoretical^2; 
disp(['Theoretical variance: ', num2str(var_theoretical)]);
 

fprintf('=== Standard ===\n');

% The second component is rarely sampled due to low weight
samples_1st_std = sum(component_chosen_std == 1);
disp(['Samples from 1st component: ', num2str(samples_1st_std)]);
disp(['Samples from 2nd component: ', num2str(N - samples_1st_std)]);

mu_sample_std = sum(samples_std)/N;
disp(['Sample mean: ', num2str(mu_sample_std)]);

m2_sample_std = sum(samples_std.^2)/N;
var_sample_std = m2_sample_std - mu_sample_std^2;
disp(['Sample variance: ', num2str(var_sample_std)]);

mean_err_std = abs((mu_sample_std - mu_theoretical) / mu_theoretical);
var_err_std = abs((var_sample_std - var_theoretical) / var_theoretical);
disp(['Relative error on mean: ', num2str(mean_err_std)]);
disp(['Relative error on variance: ', num2str(var_err_std)]);


fprintf('=== Importance ===\n');

% We find many samples from second component thanks to importance sampling
samples_1st_imp = sum(component_chosen_imp == 1);
disp(['Samples from 1st component: ', num2str(samples_1st_imp)]);
disp(['Samples from 2nd component: ', num2str(N - samples_1st_imp)]);

% Normalize weights (optional, for numerical stability)
weights = weights / sum(weights);

mu_sample_imp = sum(samples_imp .* weights);
disp(['Sample mean: ', num2str(mu_sample_imp)]);

m2_sample_imp = sum(weights .* (samples_imp.^2));
var_sample_imp = m2_sample_imp - mu_sample_imp^2;
disp(['Sample variance: ', num2str(var_sample_imp)]);

mean_err_imp = abs((mu_sample_imp - mu_theoretical) / mu_theoretical);
var_err_imp = abs((var_sample_imp - var_theoretical) / var_theoretical);
disp(['Relative error on mean: ', num2str(mean_err_imp)]);
disp(['Relative error on variance: ', num2str(var_err_imp)]);
