% Combined Scheme 1, Scheme2: Hybrid Scheme, and Sceme3: Accelerated Hybrid Scheme with Graphical Comparison
clear all; 
close all;
clc;

% Define the function and its derivative
f  = @(x) x.^2 - 2;
df = @(x) 2*x;
true_root = sqrt(2);  % Known root for error calculation

% Parameters
alpha = -0.5;
beta = 0.5;
gam = 1.0;
L   = 1.0; 
x0_scheme1 = 1;
x0_hybrid  = 1;
x0_s3 = 1;           % Initial guess for Scheme 3
tol = 1e-12;
max_iter = 50;


% Scheme 5: Memory Method
x0_s5 = 1;
xk_s5 = x0_s5;
xk_prev1 = x0_s5 - 0.1;
yk_prev1 = x0_s5 - 0.1;
zk_prev1 = x0_s5 - 0.1;
yk_prev2 = x0_s5 - 0.2;
zk_prev2 = x0_s5 - 0.2;

err_s5 = NaN(1, max_iter);
roots_s5 = NaN(1, max_iter);
s5_done = false;








% Preallocate arrays for storing errors and roots
err_scheme1 = NaN(1, max_iter);
err_hybrid  = NaN(1, max_iter);
err_s3       = NaN(1, max_iter);

roots_scheme1 = NaN(1, max_iter);
roots_scheme2  = NaN(1, max_iter);
roots_scheme3      = NaN(1, max_iter);

% Initial values
xk_s1 = x0_scheme1;
xk_hy = x0_hybrid;
xk_s3 = x0_s3;
xk_s4 = x0_s3

scheme1_done = false;
scheme2_done = false;
scheme3_done = false;
scheme4_done = false;

fprintf('Iter\tScheme 1 x_k\t\tf(x_k)\t\t Scheme 2 x_k\t\tf(x_k)\t\t Scheme 3 x_k\t\tf(x_k)\n');

for k = 1:max_iter
    % ====== Scheme 1 ======
    if ~scheme1_done
        fx_s1 = f(xk_s1);
        zk_s1 = xk_s1 + alpha * fx_s1;
        fz_s1 = f(zk_s1);
        fz_xk_s1 = (fz_s1 - fx_s1) / (zk_s1 - xk_s1);
        denom_s1 = fz_xk_s1 + beta * fx_s1;

        if abs(denom_s1) < eps
            fprintf('Scheme 1 failed due to small denominator.\n');
            scheme1_done = true;
        else
            x1_s1 = zk_s1 - ((fz_xk_s1 + fz_s1) / denom_s1) * (fz_s1 / fz_xk_s1);
            err_scheme1(k) = abs(x1_s1 - true_root);
            roots_scheme1(k) = x1_s1;
            if abs(x1_s1 - xk_s1) < tol
                scheme1_done = true;
            end
            xk_s1 = x1_s1;
        end
    end

    % ====== Scheme 2: Hybrid Scheme ======
    if ~scheme2_done
        fx_hy = f(xk_hy);
        dfx_hy = df(xk_hy);
        zk_hy = xk_hy + alpha * fx_hy;
        fz_hy = f(zk_hy);
        fz_xk_hy = (fz_hy - fx_hy) / (zk_hy - xk_hy);
        denom_hy = fz_xk_hy + beta * fx_hy;

        if abs(denom_hy) < eps
            fprintf('Scheme 2 failed due to small denominator.\n');
            scheme2_done = true;
        else
            yk = zk_hy - ((fz_xk_hy + fz_hy) / denom_hy) * (fz_hy / fz_xk_hy);
            fy = f(yk);
            x1_hy = yk - fy / dfx_hy;
            err_hybrid(k) = abs(x1_hy - true_root);
            roots_scheme2(k) = x1_hy;
            if abs(x1_hy - xk_hy) < tol
                scheme2_done = true;
            end
            xk_hy = x1_hy;
        end
    end

    % ====== Scheme 3: Accelerated Hybrid Method ======
    if ~scheme3_done
        fx_s3 = f(xk_s3);
        dfx_s3 = df(xk_s3);
        zk_s3 = xk_s3 + alpha * fx_s3;
        fz_s3 = f(zk_s3);
        fz_xk_s3 = (fz_s3 - fx_s3) / (zk_s3 - xk_s3);
        denom_s3 = fz_xk_s3 + beta * fx_s3;

        if abs(denom_s3) < eps
            fprintf('Scheme 3 failed due to small denominator.\n');
            scheme3_done = true;
        else
            yk_s3 = zk_s3 - (fz_s3 / fz_xk_s3);       % Steffensen-type step
            fy_s3 = f(yk_s3);
            x1_s3 = yk_s3 - fy_s3 / dfx_s3;           % Newton correction

            err_s3(k) = abs(x1_s3 - true_root);
            roots_scheme3(k) = x1_s3;

            if abs(x1_s3 - xk_s3) < tol
                scheme3_done = true;
            end
            xk_s3 = x1_s3;
        end
    end
    % ====== Scheme 4: Extended Hybrid Method from LaTeX Expression ======
    if ~scheme4_done
        fx_s4 = f(xk_s4);
        zk_s4 = xk_s4 + alpha * fx_s4;
        fz_s4 = f(zk_s4);
        fz_xk_s4 = (fz_s4 - fx_s4) / (zk_s4 - xk_s4);
        denom1 = fz_xk_s4 + beta * fx_s4;

        if abs(fz_xk_s4) < eps || abs(denom1) < eps
            fprintf('Scheme 4 failed due to small denominator.\n');
            scheme4_done = true;
        else
            yk_s4 = zk_s4 - ((fz_xk_s4 + fz_s4) / denom1) * (fz_s4 / fz_xk_s4);
            fy_s4 = f(yk_s4);
            
            % Break down long formula into terms for clarity
            t1 = (1 + gam * fz_xk_s4 * (xk_s4 - zk_s4)^2 + L) * (2 + alpha * fz_xk_s4) / fz_xk_s4;
            t2 = gam * (2 * (fz_s4 / fz_xk_s4) + zk_s4 - xk_s4) * fx_s4;
            t3 = -alpha * beta * (fy_s4 * fx_s4) / fz_s4;
            numerator = fz_s4 - beta * fx_s4 - 2 * L;
            t4 = - (L / fz_xk_s4) * ((L / fz_xk_s4) - alpha * beta * fx_s4 - numerator / fz_xk_s4) * ...
                 (2 * ((fz_s4 - fx_s4) / fx_s4)^2 - 3);

            correction = (t1 + t2 + t3 + t4) * (fy_s4 / fz_xk_s4);
            x1_s4 = yk_s4 - correction;

            err_s4(k) = abs(x1_s4 - true_root);
            roots_scheme4(k) = x1_s4;

            if abs(x1_s4 - xk_s4) < tol
                scheme4_done = true;
            end
            xk_s4 = x1_s4;
        end
    end
    
        % ====== Scheme 5: Memory Method ======
    if ~s5_done
        fx_s5 = f(xk_s5);

        % Compute alpha_k, beta_k, gamma_k
        [N5p, N6p, N6pp, N7p, N7ppp] = memory_derivs(xk_s5, zk_prev1, yk_prev1, xk_prev1, yk_prev1, zk_prev1, yk_prev2, zk_prev2);
        alpha_k = -1 / N5p;
        beta_k  = -N6pp / (2 * N6p);
        gamma_k = -N7ppp / (6 * N7p^2);

        % Compute z_k
        zk_s5 = xk_s5 + alpha_k * fx_s5;
        fz_s5 = f(zk_s5);
        fz_xk_s5 = (fz_s5 - fx_s5) / (zk_s5 - xk_s5);
        denom5 = fz_xk_s5 + beta_k * fx_s5;

        if abs(fz_xk_s5) < eps || abs(denom5) < eps || abs(fz_s5) < eps
            fprintf('Scheme 5 failed due to small denominator.\n');
            s5_done = true;
        else
            % Compute y_k
            yk_s5 = zk_s5 - ((fz_xk_s5 + fz_s5) / denom5) * (fz_s5 / fz_xk_s5);
            fy_s5 = f(yk_s5);

            % Compute L
            L5 = (fy_s5 * fz_xk_s5) / (fx_s5 * (1 + alpha_k + fz_xk_s5)) + ...
                 fx_s5 * (1 - beta_k + alpha_k * fz_xk_s5);

            % Compute correction term
            t1 = (1 + gamma_k * fz_xk_s5 * (xk_s5 - zk_s5)^2);
            t2 = L5 * (2 + alpha_k * fz_xk_s5) / fz_xk_s5;
            t3 = gamma_k * (2 * fz_s5 / fz_xk_s5 + zk_s5 - xk_s5) * fx_s5;
            t4 = -alpha_k * beta_k * fy_s5 * fx_s5 / fz_s5;

            numerator = fz_s5 - beta_k * fx_s5 - 2 * L5;
            t5 = - (L5 / fz_xk_s5) * ((L5 / fz_xk_s5) - alpha_k * beta_k * fx_s5 - ...
                numerator / fz_xk_s5 * (2 * ((fz_s5 - fx_s5)/fx_s5)^2 - 3));

            correction = (t1 + t2 + t3 + t4 + t5) * fy_s5 / fz_xk_s5;

            x1_s5 = yk_s5 - correction;

            err_s5(k) = abs(x1_s5 - true_root);
            roots_s5(k) = x1_s5;

            % Update past memory values
            zk_prev2 = zk_prev1;
            yk_prev2 = yk_prev1;
            xk_prev1 = xk_s5;
            yk_prev1 = yk_s5;
            zk_prev1 = zk_s5;

            if abs(x1_s5 - xk_s5) < tol
                s5_done = true;
            end
            xk_s5 = x1_s5;
        end
    end


    % Print iteration results
    %fprintf('%d\t%.12f\t%.2e\t%.12f\t%.2e\t%.12f\t%.2e\n', k, xk_s1, f(xk_s1), xk_hy, f(xk_hy), xk_s3, f(xk_s3));
    % fprintf('%d\t%.12f\t%.2e\t%.12f\t%.2e\t%.12f\t%.2e\t%.12f\t%.2e\n', ...
    %k, xk_s1, f(xk_s1), xk_hy, f(xk_hy), xk_s3, f(xk_s3), xk_s4, f(xk_s4));
    fprintf('%d\t%.12f\t%.2e\t%.12f\t%.2e\t%.12f\t%.2e\t%.12f\t%.2e\t%.12f\t%.2e\n', ...
    k, xk_s1, f(xk_s1), xk_hy, f(xk_hy), xk_s3, f(xk_s3), xk_s4, f(xk_s4), xk_s5, f(xk_s5));

    if scheme1_done && scheme2_done && scheme3_done && scheme4_done
        break;
    end
end

fprintf('\nFinal Results:\n');
fprintf('Scheme 1 root:\t\t%.12f\tf(x) = %.2e\n', xk_s1, f(xk_s1));
fprintf('Scheme 2:\t%.12f\tf(x) = %.2e\n', xk_hy, f(xk_hy));
fprintf('Scheme 3 root:\t\t%.12f\tf(x) = %.2e\n', xk_s3, f(xk_s3));
fprintf('Scheme 4 root:\t\t%.12f\tf(x) = %.2e\n', xk_s4, f(xk_s4));
fprintf('Scheme 5 root:\t\t%.12f\tf(x) = %.2e\n', xk_s5, f(xk_s5));

% ====== Plot 1: Error Convergence ======
figure;
semilogy(1:max_iter, err_scheme1, 'ro--', 'LineWidth', 2); hold on;

valid_idx = ~isnan(err_s4);
semilogy(find(valid_idx), err_s4(valid_idx), 'md-', 'LineWidth', 2);

semilogy(1:max_iter, err_hybrid,  'bs-', 'LineWidth', 2);
semilogy(1:max_iter, err_s3, 'g^-', 'LineWidth', 2);

semilogy(find(~isnan(err_s5)), err_s5(~isnan(err_s5)), 'kp-', 'LineWidth', 2);

%semilogy(1:max_iter, err_s4, 'md-', 'LineWidth', 2);
xlabel('Iteration');
ylabel('Absolute Error');
title('Convergence Comparison (Error vs Iteration)');
%legend('Scheme 1', 'Scheme 2', 'Scheme 3', 'Location', 'northeast');
legend('Scheme 1', 'Scheme 2', 'Scheme 3', 'Scheme 4', 'Scheme 5','Location', 'northeast');
grid on;

% ====== Plot 2: Root Value vs Iteration ======
figure;
plot(1:max_iter, roots_scheme1, 'ro--', 'LineWidth', 2); hold on;

valid_idx_roots = ~isnan(roots_scheme4);
plot(find(valid_idx_roots), roots_scheme4(valid_idx_roots), 'md-', 'LineWidth', 2);

plot(1:max_iter, roots_scheme2,  'bs-', 'LineWidth', 2);
plot(1:max_iter, roots_scheme3, 'g^-', 'LineWidth', 2);





%plot(1:max_iter, roots_scheme4, 'md-', 'LineWidth', 2);
plot(1:max_iter, true_root * ones(1, max_iter), 'k--', 'LineWidth', 1.5);
text(max_iter - 5, true_root + 0.01, 'True Root', 'FontSize', 10, 'Color', 'k');


plot(find(~isnan(roots_s5)), roots_s5(~isnan(roots_s5)), 'kp-', 'LineWidth', 2);
legend('Scheme 1', 'Scheme 2', 'Scheme 3', 'Scheme 4', 'Scheme 5', 'True Root', 'Location', 'best');


xlabel('Iteration');
ylabel('Approximate Root');
title('Root Approximation vs Iteration');
%legend('Scheme 1', 'Scheme 2', 'Scheme 3', 'True Root', 'Location', 'best');
%legend('Scheme 1', 'Scheme 2', 'Scheme 3', 'Scheme 4', 'True Root', 'Location', 'best');
grid on;




function [N5p, N6p, N6pp, N7p, N7ppp] = memory_derivs(xk, zk, yk, xp1, yp1, zp1, yp2, zp2)
    h = 1e-6; % Small step for finite differences

    % Define N5(t) ? some expression involving past memory
    N5 = @(t) t - 0.5 * xp1 + 0.3 * yp1 - 0.2 * zp1;
    N6 = @(t) t.^2 - xp1 + 0.1 * yp1 + 0.2 * yp2;
    N7 = @(t) t.^3 + yp2 - zp2 + xp1;

    % Derivatives (finite difference)
    N5p   = (N5(xk + h) - N5(xk - h)) / (2*h);
    N6p   = (N6(zk + h) - N6(zk - h)) / (2*h);
    N6pp  = (N6(zk + h) - 2*N6(zk) + N6(zk - h)) / (h^2);
    N7p   = (N7(yk + h) - N7(yk - h)) / (2*h);
    N7ppp = (N7(yk + 2*h) - 2*N7(yk + h) + 2*N7(yk - h) - N7(yk - 2*h)) / (2*h^3);
end




