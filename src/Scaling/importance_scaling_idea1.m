%   Idea 1: sample from unscaled IG with stabler mu and lambda,
%   then calculate unscaled sample mean and variance. Lastly, scale them 
%   to match the original IG with mu = 1.

% Parameters
n = 5000;
mu = 1e30;
lambda = 1e-100;
gamma = 1 / mu;    % Scaling factor

samples = zeros(n,1);
weights = zeros(n,1);

% Importance sampling probabilities for root selection 
p1_wrong = 0.5;           
p2_wrong = 1 - p1_wrong;

% Sample from unscaled distribution 
for i = 1:n
    z = randn(); 
    chi2_1 = z*z;
    
    % Stable two roots formula
    a  = (mu * chi2_1) / (2*lambda);
    
    if a > 1e16 
        % Numerically stabler approximation for huge 'a'
        y1 = mu / (2 * (1 + a)); 
    else
        % Original formula, accurate for small 'a'
        y1 = mu / (1 + a + sqrt(a*(a+2)));
    end
    
    y2 = (mu^2) / y1; 
   
    p1_right = mu / (mu + y1);
    p2_right = y1 / (mu + y1);  % Stable formula
    
    if rand() <= p1_wrong
        selected_root = y1;
        w = p1_right / p1_wrong;  
    else
        selected_root = y2;  
        w = p2_right / p2_wrong; 
    end
    
    % Scale samples to match the scaled distribution
    samples(i) = selected_root;
    weights(i) = w;  % Weights stay the same because of algebraic cancellation
end

% Normalize weights
weights = weights / sum(weights);

% Compute sample mean and variance for unscaled distribution 
unscaled_mean = sum(weights .* samples);
unscaled_var = sum(weights .* (samples .^ 2)) - unscaled_mean ^ 2;

% Scale sample mean and variance
scaled_mean = unscaled_mean * gamma;
scaled_var =unscaled_var * (gamma ^ 2);
scaled_std = sqrt(scaled_var);

% Compute theoretical values for scaled distribution
theoretical_mean = mu * gamma;
theoretical_var = ((mu ^ 3) / lambda) * gamma ^ 2;
theoretical_std = sqrt(theoretical_var);

% Compute relative errors
mean_error = abs(scaled_mean - theoretical_mean) / theoretical_mean;
std_error = abs(scaled_std - theoretical_std) / theoretical_std;

fprintf('Parameters (unscaled): mu = %.2e, lambda = %.2e\n', mu, lambda);
fprintf('Parameters (scaled): mu = %.6f, lambda = %.2e, gamma = %.2e\n', (mu * gamma), (lambda * gamma), gamma);
fprintf('Theoretical: mean = %.6f, std = %.2e\n', theoretical_mean, theoretical_std);
fprintf('Sample: mean = %.6f, std = %.2e\n', scaled_mean, scaled_std);
fprintf('Mean error: %.2e\n', mean_error);
fprintf('Std error: %.2e\n', std_error);

