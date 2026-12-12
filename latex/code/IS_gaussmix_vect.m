% Pre-determine component selection for all samples
component_chosen_std = (rand(N, 1) > w_original(1)) + 1;
component_chosen_imp = (rand(N, 1) > w_importance(1)) + 1;

% Pre-assign all samples to 1st component (standard and importance)
samples_std = mu1 + sigma * randn(N, 1);
samples_imp = mu1 + sigma * randn(N, 1);

% Overwrite with 2nd component samples where condition is true
samples_std(component_chosen_std == 2) = mu2 + sigma * randn(sum(component_chosen_std == 2), 1);
samples_imp(component_chosen_imp == 2) = mu2 + sigma * randn(sum(component_chosen_imp == 2), 1);

% Vectorized calculation of all weights
f_x = w_original(1) * normpdf(samples_imp, mu1, sigma) + ...
      w_original(2) * normpdf(samples_imp, mu2, sigma);
      
g_x = w_importance(1) * normpdf(samples_imp, mu1, sigma) + ...
      w_importance(2) * normpdf(samples_imp, mu2, sigma);

weights = f_x ./ g_x;