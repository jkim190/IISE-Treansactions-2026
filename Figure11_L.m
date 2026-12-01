clc
clear

N = 100;                  % number of agents
T = 1;
t_time = 100;
dt = T / t_time;

X_D_ini_mean = 8;
X_I_ini_mean = 16;

alpha = 1;
beta = 0.25;
gamma = X_D_ini_mean + 1;

delta_0 = 0.1;
c_0 = 1;
c_1 = 0.25 * c_0;
h_0 = c_0 * 1.5;
h_1 = 0.5 * h_0;
g_0 = c_0 * 3;
g_1 = g_0 * 0.9;
xi_0 = 0.8;
pi_0 = 0.75;
D_0 = 20;
dd_0 = 0.2;
phi_0 = 1;

epsilon = 0.2;            % fixed epsilon

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Simulate disruption paths once
obj = sdemrd(alpha, gamma - X_D_ini_mean, 0, beta);
[paths, time, z] = simulate(obj, t_time, ntrials = N);

span = time / t_time;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Exogenous functions
Q = zeros(t_time + 1, 1);
R = zeros(t_time + 1, 1);

for t = 1:t_time+1
    Q(t,1) = 8 + 0.75 * cos(5*pi*T/t_time*t);
    R(t,1) = 10 + 0.5 * sin(5*pi*T/t_time*t);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Three functional forms for Y
f_list = {
    @(y) y, ...
    @(y) sqrt(max(y,0)), ...
    @(y) log(1 + max(y,0))
};

legend_list = {
    '$p(Y_I)=\epsilon Y_I$', ...
    '$p(Y_I)=\epsilon\sqrt{Y_I}$', ...
    '$p(Y_I)=\epsilon\log(1+Y_I)$'
};


Y_bar_all = zeros(3, t_time + 1);
u_bar_all = zeros(3, t_time);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Loop over functional forms
for m = 1:3

    fY = f_list{m};

    Y_Graph = zeros(N, t_time + 1);
    u_Graph = zeros(N, t_time);

    for k = 1:N

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Generate initial states
        X_D = zeros(N, t_time + 1);
        X_I = zeros(N, t_time + 1);

        for i = 1:N
            X_D_Ini = normrnd(X_D_ini_mean, 1.5);
            X_I_Ini = normrnd(X_I_ini_mean, 1.0);

            X_D(i,:) = X_D_Ini + paths(:,:,i);
            X_I(i,:) = X_I_Ini;
        end

        mean_X_D = mean(X_D);

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Solve ODEs
        F_lambda_bar = @(t, lambda_bar) ((1 - delta_0)^2 / g_0) * lambda_bar.^2 ...
                                        - 2 * epsilon * lambda_bar - c_0;
        [~, lambda_bar] = ode45(F_lambda_bar, span, h_0);
        lambda_bar = flip(lambda_bar);

        F_lambda = @(t, lambda) (lambda.^2 / g_0) - 2 * epsilon * lambda ...
                                - c_0 - phi_0 * epsilon^2;
        [~, lambda] = ode45(F_lambda, span, h_0);
        lambda = flip(lambda);

        eta_epsilon = zeros(t_time + 1, 1);
        eta_bar = zeros(t_time + 1, 1);
        nu_epsilon = zeros(t_time + 1, 1);
        nu_bar = zeros(t_time + 1, 1);
        eta = zeros(t_time + 1, 1);

        for t = 1:t_time+1
            eta_epsilon(t) = alpha - epsilon + ((-1 + delta_0)^2 / g_0) * lambda_bar(t);

            eta_bar(t) = (exp(-T * eta_epsilon(t)) * ...
                         (exp(span(t) * eta_epsilon(t)) - exp(T * eta_epsilon(t))) * ...
                         lambda_bar(t) * (g_0 * pi + (-1 + delta_0) * g_1)) / ...
                         (g_0 * (alpha - epsilon) + (-1 + delta_0)^2 * lambda_bar(t));

            nu_epsilon(t) = Q(t) - (1 - delta_0) * xi_0 * R(t) / g_0 - (D_0 - dd_0 * R(t));

            nu_bar(t) = (R(t) * epsilon + nu_epsilon(t) * lambda_bar(t) + alpha * gamma * eta_bar(t) - c_1 ...
                        - exp((span(t) - T) * (eta_epsilon(t) - alpha)) * ...
                        (R(t) * epsilon + nu_epsilon(t) * lambda_bar(t) + alpha * gamma * eta_bar(t) ...
                        - c_1 + (eta_epsilon(t) - alpha) * h_1)) / (eta_epsilon(t) - alpha);

            eta(t) = -(-1 + exp((span(t) - T) * (g_0 * (alpha - epsilon) + lambda(t)) / g_0)) ...
                     * lambda(t) * g_1 / (g_0 * (alpha - epsilon) + lambda(t));
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Forward simulation
        Y_bar = zeros(t_time + 1, 1);
        Y = zeros(t_time + 1, 1);

        P_bar = zeros(t_time, 1);
        u_bar = zeros(t_time, 1);
        P = zeros(t_time, 1);
        u = zeros(t_time, 1);

        Y_bar(1) = mean(X_I(:,1));
        Y(1) = X_I(1,1);

        for t = 1:t_time

            fy_bar = fY(Y_bar(t));
            fy     = fY(Y(t));

            P_bar(t) = lambda_bar(t) * Y_bar(t) + eta_bar(t) * mean_X_D(t) + nu_bar(t);

            u_bar(t) = -((1 - delta_0) * P_bar(t) - g_1 * mean_X_D(t) + xi_0 * R(t)) / g_0;

            dY_bar = (Q(t) + (1 - delta_0) * u_bar(t) - (D_0 - dd_0 * R(t)) ...
                    - (pi_0 * mean_X_D(t) - epsilon * fy_bar)) * dt;

            Y_bar(t + 1) = Y_bar(t) + dY_bar;

            nu_epsilon_2 = Q(t) - (-delta_0 * P_bar(t) + xi_0 * R(t)) / g_0 ...
                         + (delta_0 * (1 - delta_0) * P_bar(t) + delta_0 * g_1 * mean_X_D(t) ...
                         + delta_0 * xi_0 * R(t)) / g_0 ...
                         - (D_0 - dd_0 * R(t)) - pi_0 * mean_X_D(t);

            nu_t = (1 / (g_0 * epsilon - lambda(t))) * ...
                 ( -g_0 * (epsilon * R(t) + nu_epsilon_2 * lambda(t) + alpha * gamma * eta(t) ...
                 - c_1 - phi_0 * epsilon^2 * fy_bar) ...
                 + exp(-(span(t) - T) * (g_0 * epsilon - lambda(t)) / g_0) * ...
                 (-g_0 * c_1 + (-g_0 * epsilon + lambda(t)) * h_1 ...
                 + g_0 * (epsilon * R(t) + nu_epsilon_2 * lambda(t) + alpha * gamma * eta(t) ...
                 - phi_0 * epsilon^2 * fy_bar)) );

            P(t) = lambda(t) * Y(t) + eta(t) * X_D(1,t) + nu_t;

            u(t) = -(P(t) - delta_0 * P_bar(t) - g_1 * X_D(1,t) + xi_0 * R(t)) / g_0;

            dY = (Q(t) + u(t) - delta_0 * u_bar(t) - (D_0 - dd_0 * R(t)) ...
                - (pi_0 * mean_X_D(t) - epsilon * fy)) * dt;

            Y(t + 1) = Y(t) + dY;
        end

        Y_Graph(k,:) = Y(:)';
        u_Graph(k,:) = u(:)';
    end

    Y_bar_all(m,:) = mean(Y_Graph, 1);
    u_bar_all(m,:) = mean(u_Graph, 1);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Plot mean Y
figure(1)
plot(span, Y_bar_all(1,:), '-',  'LineWidth', 1.0)
hold on
plot(span, Y_bar_all(2,:), '--', 'LineWidth', 1.0)
hold on
plot(span, Y_bar_all(3,:), '-.',  'LineWidth', 1.0)
hold on

i1 = ylabel('$\overline{Y}_I(t)$');
set(i1, 'interpreter', 'latex');

i2 = legend(legend_list{:}, 'Location', 'northeast');
set(i2, 'interpreter', 'latex');

i3 = xlabel('time');
set(i3, 'interpreter', 'latex');
i4 = xlabel('$time$');
set(i4, 'interpreter', 'Latex');

ylim([0 20])
set(i4,'interpreter','Latex');
set(i1,'FontSize',14);
set(i2,'FontSize',12);
set(i4,'FontSize',14);
set(gca,'FontSize',12);  % X-axis and Y-axis tick numbers