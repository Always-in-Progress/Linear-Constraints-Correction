clear;
close all;
clc;

lb = [-3, -1, 2, -4, 0, 1, -6, -5]';
ub = [6, 4, 10, 8, 11, 3, 4, 4]';
X_gen = lb + rand(1, 100) .* (ub - lb);
A_ieq = [6, -3, 1, 7, -5, 0, -3, 8];
b_ieq = 12;

[X_cor, correction_info] = linear_constraints_correction(X_gen, lb, ub, [], [], A_ieq, b_ieq);