% Inverse gaussian IG(1,3)
mu = 1;
lambda = 3;

% z ~ N(0,1)
z = randn();
v = z^2; 

delta = 4*mu*lambda*v + (mu^2)*(v^2);
x1 = mu + (mu^2 * v)/(2*lambda) - (mu / (2*lambda)) * sqrt(delta);
x2 = mu^2 / x1;

% u ~ U(0,1)
u = rand();
if u <= mu /(mu + x1)
    x = x1;
else
    x = x2;
end