function [samples, weights] = importance_method(N, mu, lambda)
    % Vectorized generation of all necessary random inputs
    z_all = randn(N, 1);
    r_selection = rand(N, 1);
    
    v = z_all .^ 2;
    
    % Michael_et_al_1976 calculation of ym, y1, y2 (vectorized)
    ym = mu + (mu * mu * v) / (2 * lambda);
    delta = (4 * lambda * mu * v) + (mu^2 * v.^2);
    y2 = ym + (mu / (2 * lambda)) * sqrt(delta);
    y1 = (mu^2) ./ y2;  

    % Importance probability for root selection
    p1_wrong = 0.5; 
    p2_wrong = 1 - p1_wrong;
        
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