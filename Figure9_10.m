clc
clear

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Parameters
N = 100;          % number of agents/retailers
numSim = 1000;    % number of simulation replications

T = 1;
t_time = 100;
dt = T/t_time;

X_D_ini_mean = 8;
X_I_ini_mean = 16;

alpha = 1;
beta = 0.25;
gamma = X_D_ini_mean + 1;

delta_0 = 0.1;

c_0 = 1;
c_1 = 0.75 * c_0;

h_0 = c_0 * 1.5;
h_1 = 0.5 * h_0;

g_0 = c_0 * 3;
g_1 = g_0 * 0.9;

xi_0 = 0.8;
pi_0 = 0.75;

D_0 = 20;
dd_0 = 0.2;

phi_0 = 1;
epsilon = 0.2; % linear panic buying response

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Storage across simulation replications
u_opt_Graph = zeros(numSim, t_time);
Y_opt_Graph = zeros(numSim, t_time+1);

u_myopic_Graph = zeros(numSim, t_time);
Y_myopic_Graph = zeros(numSim, t_time+1);

J_opt_Graph = zeros(numSim,1);
J_myopic_Graph = zeros(numSim,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Main simulation loop
for k = 1:numSim

    % Reset state variables for each simulation replication
    X_D = zeros(N, t_time+1);
    X_I = zeros(N, t_time+1);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Exogenous demand process
    obj = sdemrd(alpha, gamma - X_D_ini_mean, 0, beta);
    [paths, time, z] = simulate(obj, t_time, ntrials = N);

    for i = 1:N
        X_D_Ini = normrnd(X_D_ini_mean, 1.5);
        X_I_Ini = normrnd(X_I_ini_mean, 1.0);

        X_D(i,:) = X_D_Ini + paths(:,:,i);
        X_I(i,:) = X_I_Ini;
    end

    mean_X_D = mean(X_D);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Exogenous regular replenishment and retail price
    Q = zeros(t_time+1,1);
    R = zeros(t_time+1,1);

    for t = 1:t_time+1
        Q(t,1) = 8 + 0.75 * cos(5*pi*T/t_time*t);
        R(t,1) = 10 + 0.5 * sin(5*pi*T/t_time*t);
    end

    span = time / t_time;
    span_u = span;
    span_u(end) = [];

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Optimal policy: solve Riccati-type equations
    % lambda_bar corresponds to the aggregate continuation-value coefficient.
    % lambda corresponds to the individual continuation-value coefficient.

    F_lambda_bar = @(t,lambda_bar) ((1-delta_0).^2 ./ g_0 .* lambda_bar .* lambda_bar ...
                        - 2 .* epsilon .* lambda_bar - c_0);

    [~, lambda_bar] = ode45(F_lambda_bar, span, h_0);
    lambda_bar = flip(lambda_bar);

    F_lambda = @(t,lambda) (lambda .* lambda ./ g_0 - 2 .* epsilon .* lambda ...
                - c_0 - phi_0 * epsilon^2);

    [~, lambda] = ode45(F_lambda, span, h_0);
    lambda = flip(lambda);

    eta_epsilon = zeros(t_time+1,1);
    eta_bar = zeros(t_time+1,1);
    nu_epsilon = zeros(t_time+1,1);
    nu_bar = zeros(t_time+1,1);
    eta = zeros(t_time+1,1);

    for t = 1:t_time+1

        eta_epsilon(t) = alpha - epsilon ...
            + (-1 + delta_0)^2 / g_0 * lambda_bar(t);

        % Important: use pi_0, not MATLAB pi
        eta_bar(t) = (exp(-T * eta_epsilon(t)) * ...
            (exp(span(t) * eta_epsilon(t)) - exp(T * eta_epsilon(t))) * ...
            lambda_bar(t) * (g_0 * pi_0 + (-1 + delta_0) * g_1)) / ...
            (g_0 * (alpha - epsilon) + (-1 + delta_0)^2 * lambda_bar(t));

        nu_epsilon(t) = Q(t) - (1 - delta_0) * xi_0 * R(t) / g_0 ...
            - (D_0 - dd_0 * R(t));

        nu_bar(t) = (R(t) * epsilon + nu_epsilon(t) * lambda_bar(t) ...
            + alpha * gamma * eta_bar(t) - c_1 ...
            - exp((span(t) - T) * (eta_epsilon(t) - alpha)) * ...
            (R(t) * epsilon + nu_epsilon(t) * lambda_bar(t) ...
            + alpha * gamma * eta_bar(t) - c_1 ...
            + (eta_epsilon(t) - alpha) * h_1)) / ...
            (eta_epsilon(t) - alpha);

        eta(t) = -(-1 + exp((span(t) - T) * ...
            (g_0 * (alpha - epsilon) + lambda(t)) / g_0)) ...
            * lambda(t) * g_1 / ...
            (g_0 * (alpha - epsilon) + lambda(t));
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Initialize optimal and myopic states
    Y_bar = zeros(t_time+1,1);
    Y_opt = zeros(t_time+1,1);

    Y_myopic_bar = zeros(t_time+1,1);
    Y_myopic = zeros(t_time+1,1);

    P_bar = zeros(t_time,1);
    u_bar = zeros(t_time,1);

    P = zeros(t_time,1);
    u_opt = zeros(t_time,1);

    u_myopic_bar = zeros(t_time,1);
    u_myopic = zeros(t_time,1);

    Y_bar(1) = mean(X_I(:,1));
    Y_opt(1) = X_I(1,1);

    Y_myopic_bar(1) = mean(X_I(:,1));
    Y_myopic(1) = X_I(1,1);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Time loop
    for t = 1:t_time

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Optimal aggregate continuation value and aggregate policy
        % P_bar(t) corresponds to the aggregate continuation-value term
        % overline{lambda}(t).

        P_bar(t) = lambda_bar(t) * Y_bar(t) ...
            + eta_bar(t) * mean_X_D(t) + nu_bar(t);

        u_bar(t) = -((1 - delta_0) * P_bar(t) ...
            - g_1 * mean_X_D(t) + xi_0 * R(t)) / g_0;

        dY_bar(t) = (Q(t) + (1 - delta_0) * u_bar(t) ...
            - (D_0 - dd_0 * R(t)) ...
            - (pi_0 * mean_X_D(t) - epsilon * Y_bar(t))) * dt;

        Y_bar(t+1) = Y_bar(t) + dY_bar(t);

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Optimal individual continuation value and individual policy
        % P(t) corresponds to lambda(x,t).
        % The optimal emergency ordering policy follows:
        %
        %   u_opt(t) = -[ P(t) - delta_0 * P_bar(t)
        %                 - g_1 * X_D(1,t) + xi_0 * R(t) ] / g_0
        %
        % This corresponds to
        %
        %   v_hat(x,t) = -[ lambda(x,t) - delta_0 * lambda_bar(t)
        %                   - g_1 X_D(t) + xi_0 R(t) ] / g_0.
        %
        % Thus, the optimal policy includes the mean field continuation-value
        % term through - delta_0 * P_bar(t).

        nu_epsilon_2(t) = Q(t) ...
            - (-delta_0 * P_bar(t) + xi_0 * R(t)) / g_0 ...
            + (delta_0 * (1 - delta_0) * P_bar(t) ...
            + delta_0 * g_1 * mean_X_D(t) ...
            + delta_0 * xi_0 * R(t)) / g_0 ...
            - (D_0 - dd_0 * R(t)) ...
            - pi_0 * mean_X_D(t);

        nu(t) = 1 / (g_0 * epsilon - lambda(t)) * ...
            (-g_0 * (epsilon * R(t) + nu_epsilon_2(t) * lambda(t) ...
            + alpha * gamma * eta(t) - c_1 ...
            - phi_0 * epsilon^2 * Y_bar(t)) ...
            + exp(-(span(t) - T) * ...
            (g_0 * epsilon - lambda(t)) / g_0) * ...
            (-g_0 * c_1 + (-g_0 * epsilon + lambda(t)) * h_1 ...
            + g_0 * (epsilon * R(t) + nu_epsilon_2(t) * lambda(t) ...
            + alpha * gamma * eta(t) ...
            - phi_0 * epsilon^2 * Y_bar(t))));

        P(t) = lambda(t) * Y_opt(t) ...
            + eta(t) * X_D(1,t) + nu(t);

        u_opt(t) = -(P(t) - delta_0 * P_bar(t) ...
            - g_1 * X_D(1,t) + xi_0 * R(t)) / g_0;

        dY_opt(t) = (Q(t) + u_opt(t) - delta_0 * u_bar(t) ...
            - (D_0 - dd_0 * R(t)) ...
            - (pi_0 * mean_X_D(t) - epsilon * Y_opt(t))) * dt;

        Y_opt(t+1) = Y_opt(t) + dY_opt(t);

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Myopic benchmark policy
        %
        % The myopic benchmark removes the continuation-value term
        % lambda(x,t) - delta_0 * lambda_bar(t) from the optimal policy
        % and retains only the current-period benefit and cost of
        % emergency ordering:
        %
        %   v^M(t) = max{0, [g_1 X_D(t) - xi_0 R(t)] / g_0 }.
        %
        % This policy does not internalize future inventory dynamics,
        % imperfect replenishment feedback, or panic-buying-induced
        % bullwhip costs when choosing the emergency ordering rate.
        %
        % However, its performance is evaluated using the same total
        % cost function as the optimal policy.

        u_myopic_bar(t) = max(0, ...
            (g_1 * mean_X_D(t) - xi_0 * R(t)) / g_0);

        dY_myopic_bar(t) = (Q(t) + (1 - delta_0) * u_myopic_bar(t) ...
            - (D_0 - dd_0 * R(t)) ...
            - (pi_0 * mean_X_D(t) - epsilon * Y_myopic_bar(t))) * dt;

        Y_myopic_bar(t+1) = Y_myopic_bar(t) + dY_myopic_bar(t);

        u_myopic(t) = max(0, ...
            (g_1 * X_D(1,t) - xi_0 * R(t)) / g_0);

        dY_myopic(t) = (Q(t) + u_myopic(t) ...
            - delta_0 * u_myopic_bar(t) ...
            - (D_0 - dd_0 * R(t)) ...
            - (pi_0 * mean_X_D(t) - epsilon * Y_myopic(t))) * dt;

        Y_myopic(t+1) = Y_myopic(t) + dY_myopic(t);

    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Compute objective values for this simulation replication
    %
    % Both the optimal policy and the myopic benchmark are evaluated
    % using the same policy-dependent total cost function.
    % Therefore, phi_0 enters the cost evaluation for both policies,
    % even though it does not appear directly in the myopic decision rule.

    J_opt = 0;
    J_myopic = 0;

    for t = 1:t_time

        bullwhip_opt = 0.5 * phi_0 * epsilon^2 ...
            * (Y_opt(t) - Y_bar(t))^2;

        bullwhip_myopic = 0.5 * phi_0 * epsilon^2 ...
            * (Y_myopic(t) - Y_myopic_bar(t))^2;

        running_opt = 0.5 * c_0 * Y_opt(t)^2 ...
            - c_1 * Y_opt(t) ...
            + 0.5 * g_0 * u_opt(t)^2 ...
            - g_1 * X_D(1,t) * u_opt(t) ...
            + xi_0 * R(t) * u_opt(t) ...
            + epsilon * R(t) * Y_opt(t) ...
            + bullwhip_opt;

        running_myopic = 0.5 * c_0 * Y_myopic(t)^2 ...
            - c_1 * Y_myopic(t) ...
            + 0.5 * g_0 * u_myopic(t)^2 ...
            - g_1 * X_D(1,t) * u_myopic(t) ...
            + xi_0 * R(t) * u_myopic(t) ...
            + epsilon * R(t) * Y_myopic(t) ...
            + bullwhip_myopic;

        J_opt = J_opt + running_opt * dt;
        J_myopic = J_myopic + running_myopic * dt;

    end

    terminal_opt = 0.5 * h_0 * Y_opt(end)^2 ...
        - h_1 * Y_opt(end);

    terminal_myopic = 0.5 * h_0 * Y_myopic(end)^2 ...
        - h_1 * Y_myopic(end);

    J_opt = J_opt + terminal_opt;
    J_myopic = J_myopic + terminal_myopic;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Store paths and costs
    u_opt_Graph(k,:) = u_opt(:);
    Y_opt_Graph(k,:) = Y_opt(:);

    u_myopic_Graph(k,:) = u_myopic(:);
    Y_myopic_Graph(k,:) = Y_myopic(:);

    J_opt_Graph(k,1) = J_opt;
    J_myopic_Graph(k,1) = J_myopic;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Average paths and costs across simulation replications
u_opt_mean = mean(u_opt_Graph, 1);
Y_opt_mean = mean(Y_opt_Graph, 1);

u_myopic_mean = mean(u_myopic_Graph, 1);
Y_myopic_mean = mean(Y_myopic_Graph, 1);

J_opt_mean = mean(J_opt_Graph);
J_myopic_mean = mean(J_myopic_Graph);

cost_reduction = 100 * (J_myopic_mean - J_opt_mean) / J_myopic_mean;

fprintf('Average optimal policy cost over %d simulations: %.4f\n', ...
    numSim, J_opt_mean);
fprintf('Average myopic benchmark cost over %d simulations: %.4f\n', ...
    numSim, J_myopic_mean);
fprintf('Cost reduction from optimal policy: %.2f%%\n', cost_reduction);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot emergency ordering comparison
fontSize = 16;
legendFontSize = 14;
lineWidth = 1.0;

figure(1)
plot(span_u, u_opt_mean, '-', 'LineWidth', lineWidth)
hold on
plot(span_u, u_myopic_mean, '--', 'LineWidth', lineWidth)
hold off

set(gca, 'FontSize', fontSize)

i1 = ylabel('\textrm{Average emergency ordering rate}');
set(i1, 'interpreter', 'Latex', 'FontSize', fontSize);

i2 = legend({'Optimal policy', 'Myopic benchmark'});
set(i2, 'interpreter', 'Latex', 'FontSize', legendFontSize, ...
    'Location', 'northeast');

i4 = xlabel('\textrm{Time}');
set(i4, 'interpreter', 'Latex', 'FontSize', fontSize);

ylim([0 8])
%grid on

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot inventory comparison
figure(2)
plot(span, Y_opt_mean, '-', 'LineWidth', lineWidth)
hold on
plot(span, Y_myopic_mean, '--', 'LineWidth', lineWidth)
hold off

set(gca, 'FontSize', fontSize)

i1 = ylabel('\textrm{Average inventory level}');
set(i1, 'interpreter', 'Latex', 'FontSize', fontSize);

i2 = legend({'Optimal policy', 'Myopic benchmark'});
set(i2, 'interpreter', 'Latex', 'FontSize', legendFontSize, ...
    'Location', 'northeast');

i4 = xlabel('\textrm{Time}');
set(i4, 'interpreter', 'Latex', 'FontSize', fontSize);

ylim([0 20])
%grid on

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot cost comparison
figure(3)
bar([J_opt_mean, J_myopic_mean])

set(gca, ...
    'XTickLabel', {'\textrm{Optimal policy}', '\textrm{Myopic benchmark}'}, ...
    'TickLabelInterpreter', 'latex', ...
    'FontSize', fontSize)

i1 = ylabel('\textrm{Average total cost}');
set(i1, 'interpreter', 'Latex', 'FontSize', fontSize);

title('\textrm{Cost comparison between optimal and myopic policies}', ...
    'FontSize', fontSize, 'Interpreter', 'Latex')

%grid on