function [samples] = standard_method(N, mu, lambda)
    % Vectorized generation of all necessary random inputs
    z_all = randn(N, 1);
    r_selection = rand(N, 1);

    v = z_all .^ 2;
    
    % Michael_et_al_1976 calculation of y1, y2 (vectorized)
    ym = mu + (mu * mu * v) / (2 * lambda);
    delta = (4 * lambda * mu * v) + (mu^2 * v.^2);
    y2 = ym + (mu / (2 * lambda)) * sqrt(delta);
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