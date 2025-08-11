clear;
close all;
clc;

lb = [-8, -15, -2, 0, -3, -10]';
ub = [9, 7, 4, 5, 8, 2]';

N_D = size(lb, 1);
N_P = 100;

X_gen = lb + rand(N_D, N_P) .* (ub - lb);
A_eq = [4, 3, 5, -7, 6, -8];
b_eq = -2;
A_ieq = [-7, -4, 8, -5, 0, 1];
b_ieq = 14;

[X_cor, correction_info] = linear_constraints_correction(X_gen, lb, ub, A_eq, b_eq, A_ieq, b_ieq);