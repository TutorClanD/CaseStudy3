function [y, v] = measure(A, x, nu)
y0 = A*x;                                  % noiseless data
m  = size(A,1);                            % number of measurements
v  = nu*norm(y0)/sqrt(m)*randn(m,1);       % noise vector
y  = y0 + v;                               % data = signal + noise
end