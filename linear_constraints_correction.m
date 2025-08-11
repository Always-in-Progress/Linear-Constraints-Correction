function [X_cor, correction_info] = linear_constraints_correction(X_gen, lb, ub, A_eq, b_eq, A_ieq, b_ieq, ...
                                    W_multiplicator)
    % LINEAR_CONSTRAINTS_CORRECTION  Correction of generated random vectors.
    %                                A methodology of correction of generated random vectors,
    %                                facilitating corrected vectors to range within variable
    %                                boundaries and to meet linear constraints

    if ~exist('W_multiplicator', 'var')
        W_multiplicator = 1e6;
    end

    Ab_eq = [A_eq, b_eq];
    
    M_eq = size(A_eq, 1);
    M_ieq = size(A_ieq, 1);
    [N_D, N_P] = size(X_gen);

    % Invoke Python for an accurate computation of the reduced row echelon form of Ab_eq
    Ab_eq_py = py.numpy.array(Ab_eq);
    Ab_eq_RREF_sym = py.sympy.Matrix(Ab_eq_py).rref();
    Ab_eq_RREF_raw = double(py.numpy.asarray(Ab_eq_RREF_sym(1), dtype = 'float'));
    if size(Ab_eq, 1) == 1
        Ab_eq_RREF = Ab_eq ./ Ab_eq(find(Ab_eq ~= 0, 1));
    else
        Ab_eq_RREF = reshape(Ab_eq_RREF_raw, size(Ab_eq_RREF_raw, 2), size(Ab_eq_RREF_raw, 3));
    end

    R_A_eq = sum(any(Ab_eq_RREF(:, 1:end - 1), 2), 1);
    R_Ab_eq = sum(any(Ab_eq_RREF, 2), 1);

    % pivots_eq: Nonzero pivot columns in each row of Ab_eq_RREF
    % non_pivots_eq: Other columns except the end column in each row of Ab_eq_RREF
    pivots_eq = zeros(1, R_A_eq);
    for count = 1:R_A_eq
        pivots_eq(1, count) = find(Ab_eq_RREF(count, :), 1);
    end
    non_pivots_eq = find(~ismember(1:N_D, pivots_eq));

    if ~isempty(A_eq)
        A_eq_tilde = Ab_eq_RREF(:, non_pivots_eq);
        b_eq_tilde = Ab_eq_RREF(:, end);
    end
    
    if R_A_eq < R_Ab_eq
        X_cor = [];
        correction_info.is_feasible = false(1, N_P);
        correction_info.does_X_cor_exceed.by_bit = true(N_D, N_P);
        correction_info.does_X_cor_exceed.globally = true(1, N_P);
        correction_info.is_equation_equal_to_b.by_bit = false(M_eq, N_P);
        correction_info.is_equation_equal_to_b.globally = false;
        correction_info.is_inequality_less_than_b.by_bit = false(M_ieq, N_P);
        correction_info.is_inequality_less_than_b.globally = false;
    
    else
        lb_base = lb(non_pivots_eq, :);
        ub_base = ub(non_pivots_eq, :);
        if isempty(A_eq)
            A_new = A_ieq;
            b_new = b_ieq;
            [X_cor, ~] = linear_inequalities_constraints_correction(X_gen, lb, ub, A_new, ...
                         b_new, W_multiplicator);

            correction_info.is_feasible = all((X_cor - lb >= -1e-12) & (X_cor - ub <= 1e-12)) ...
                                          & all((A_ieq * X_cor - b_ieq) <= 1e-12);
            correction_info.does_X_cor_exceed.by_bit = (X_cor - lb < -1e-12) | (X_cor - ub > 1e-12);
            correction_info.does_X_cor_exceed.globally = any((X_cor - lb < -1e-12) | (X_cor - ub > 1e-12));
            correction_info.is_equation_equal_to_b.by_bit = [];
            correction_info.is_equation_equal_to_b.globally = [];
            correction_info.is_inequality_less_than_b.by_bit = (A_ieq * X_cor - b_ieq) <= 1e-12;
            correction_info.is_inequality_less_than_b.globally = all((A_ieq * X_cor - b_ieq) <= 1e-12);

        elseif isempty(A_ieq)
            b_eq_tilde_plus = b_eq_tilde - lb(pivots_eq, end);
            b_eq_tilde_minus = b_eq_tilde - ub(pivots_eq, end);

            A_new = [-A_eq_tilde; A_eq_tilde];
            b_new = [-b_eq_tilde_minus; b_eq_tilde_plus];
            X_gen_base = X_gen(non_pivots_eq, :);
            [X_cor_base, ~] = linear_inequalities_constraints_correction(X_gen_base, lb_base, ...
                              ub_base, A_new, b_new, W_multiplicator);
            if isempty(X_cor_base)
                X_cor_base = X_gen_base;
            end
            X_cor(pivots_eq, :) = b_eq_tilde - A_eq_tilde * X_cor_base;
            X_cor(non_pivots_eq, :) = X_cor_base;

            correction_info.is_feasible = all((X_cor - lb >= -1e-12) & (X_cor - ub <= 1e-12)) ...
                                          & all(abs(A_eq * X_cor - b_eq) <= 1e-12);
            correction_info.does_X_cor_exceed.by_bit = (X_cor - lb < -1e-12) | (X_cor - ub > 1e-12);
            correction_info.does_X_cor_exceed.globally = any((X_cor - lb < -1e-12) | (X_cor - ub > 1e-12));
            correction_info.is_equation_equal_to_b.by_bit = abs(A_eq * X_cor - b_eq) <= 1e-12;
            correction_info.is_equation_equal_to_b.globally = all(abs(A_eq * X_cor - b_eq) <= 1e-12);
            correction_info.is_inequality_less_than_b.by_bit = [];
            correction_info.is_inequality_less_than_b.globally = [];

        else
            b_eq_tilde_plus = b_eq_tilde - lb(pivots_eq, end);
            b_eq_tilde_minus = b_eq_tilde - ub(pivots_eq, end);

            A_new = [-A_eq_tilde; A_eq_tilde; A_ieq(:, non_pivots_eq) - A_ieq(:, pivots_eq) * A_eq_tilde];
            b_new = [-b_eq_tilde_minus; b_eq_tilde_plus; b_ieq - A_ieq(:, pivots_eq) * b_eq_tilde];
            X_gen_base = X_gen(non_pivots_eq, :);
            [X_cor_base, ~] = linear_inequalities_constraints_correction(X_gen_base, lb_base, ...
                              ub_base, A_new, b_new, W_multiplicator);
            if isempty(X_cor_base)
                X_cor_base = X_gen_base;
            end
            X_cor(pivots_eq, :) = b_eq_tilde - A_eq_tilde * X_cor_base;
            X_cor(non_pivots_eq, :) = X_cor_base;

            correction_info.is_feasible = all((X_cor - lb >= -1e-12) & (X_cor - ub <= 1e-12)) ...
                                          & all(abs(A_eq * X_cor - b_eq) <= 1e-12) & ...
                                          all((A_ieq * X_cor - b_ieq) <= 1e-12);
            correction_info.does_X_cor_exceed.by_bit = (X_cor - lb < -1e-12) | (X_cor - ub > 1e-12);
            correction_info.does_X_cor_exceed.globally = any((X_cor - lb < -1e-12) | (X_cor - ub > 1e-12));
            correction_info.is_equation_equal_to_b.by_bit = abs(A_eq * X_cor - b_eq) <= 1e-12;
            correction_info.is_equation_equal_to_b.globally = all(abs(A_eq * X_cor - b_eq) <= 1e-12);
            correction_info.is_inequality_less_than_b.by_bit = (A_ieq * X_cor - b_ieq) <= 1e-12;
            correction_info.is_inequality_less_than_b.globally = all((A_ieq * X_cor - b_ieq) <= 1e-12);
        
        end

    end

end