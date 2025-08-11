clear;
close all;
clc;

lb = [-8, -15, -2, 1, -3, -10]';
ub = [9, 7, 11, 7, 8, 2]';

N_D = size(lb, 1);
N_P = 10000;

X_gen = lb + rand(N_D, N_P) .* (ub - lb);
A_eq = [4, 3, 5, -7, 6, -8; -7, -4, 8, -5, 0, 8; 10, 3, -3, 6, -7, 2; 2, -3, -7, 5, -6, 3];
b_eq = [-2; -74; -9; -8];
A_ieq = [];
b_ieq = [];

[X_cor, correction_info] = linear_constraints_correction(X_gen, lb, ub, A_eq, b_eq, A_ieq, b_ieq);