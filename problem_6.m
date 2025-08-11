clear;
close all;
clc;

lb = [-3, -10]';
ub = [8, 2]';

N_D = size(lb, 1);
N_P = 1;

X_gen = lb + rand(N_D, N_P) .* (ub - lb);
A_eq = [];
b_eq = [];
A_ieq = [-1.1780, 1.4673; 0.6013, -1.3283; 1.1072, -1.5313];
b_ieq = [-1.4673; 10.2552; -3.6312];
A_ieq = A_ieq([1, 3], :);
b_ieq = b_ieq([1, 3], :);

[X_cor, correction_info] = linear_constraints_correction(X_gen, lb, ub, A_eq, b_eq, A_ieq, b_ieq);