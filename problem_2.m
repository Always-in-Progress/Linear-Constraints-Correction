clear;
close all;
clc;


lb = [-5, -3, -6, 0]';
ub = [7, 1, -2, 6]';

N_D = size(lb, 1);
N_P = 100;

X_gen = lb + rand(N_D, N_P) .* (ub - lb);
A_eq = [1, 1, 1, 1; 0, 2, 1, 1];
b_eq = [-1, 1]';

[X_cor, correction_info] = linear_constraints_correction(X_gen, lb, ub, A_eq, b_eq, [], []);