clc
clear
N=100; % number of agents;
T=1;
t_time=100;
dt=T/t_time;
X_D_ini_mean=8; 
X_I_ini_mean=16;
alpha=1;
beta=0.25;
c_0=1;
c_1=0.25*c_0;
gamma=X_D_ini_mean+1;
h_0=c_0*1.5;
h_1=0.5*h_0;
g_0=c_0*3;
g_1=g_0*0.9;
xi_0=0.8;
pi_0=0.75;
D_0=20;
dd_0=0.2;
phi_0=1;
epsilon=0.2;
delta_0=0.1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
    X_D_Ini=normrnd(X_D_ini_mean,1.5);
    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end




for k=1:N


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
phi_0=0;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end



mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
%eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta0=mean(u_Graph);
Y_bar_Graph_delta0=mean(Y_Graph);
Panic_buying_phi0=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta0;
end

for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
phi_0=3;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end


mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta1=mean(u_Graph);
Y_bar_Graph_delta1=mean(Y_Graph);
Panic_buying_phi2=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta1;

end

for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
phi_0=6;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end


mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta2=mean(u_Graph);
Y_bar_Graph_delta2=mean(Y_Graph);
Panic_buying_phi4=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta2;
end


for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
phi_0=9;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end


mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta3=mean(u_Graph);
Y_bar_Graph_delta3=mean(Y_Graph);
Panic_buying_phi6=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta3;
end

for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
phi_0=12;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end


mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta4=mean(u_Graph);
Y_bar_Graph_delta4=mean(Y_Graph);
Panic_buying_phi8=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta4;
end

%%%%%%%%%%%
%%%%%%%%%%%
span_u=span;
span_u(t_time+1,:)=[];

% =====================================================================
% Mean-field PBD for the phi_0 comparison (Figure 1 only).
% The original individual simulations above are preserved unchanged.
% The population mean dual system does not contain phi_0; hence its
% theoretical mean PBD is the same for phi_0 = 0, 3, 6, 9, and 12.
% This plots the mean-field prediction, NOT a claim that the finite-N
% simulations above have numerically converged.
% The original random initial conditions and ALL delta_0 code are unchanged.
% =====================================================================

% Retain original finite-sample outputs for diagnostics.
Panic_buying_phi0_sim = Panic_buying_phi0;
Panic_buying_phi2_sim = Panic_buying_phi2;
Panic_buying_phi4_sim = Panic_buying_phi4;
Panic_buying_phi6_sim = Panic_buying_phi6;
Panic_buying_phi8_sim = Panic_buying_phi8;

% Mean demand state: dXbar/dt = -alpha*(Xbar - gamma).
mean_time_phi = (0:t_time)' * dt;
% Use the SAME simulated initial demand and inventory states as Figure 2.
% In the original code these states are common across all scenarios.
mean_XD_initial_common = mean(X_D(:,1));
mean_YI_initial_common = mean(X_I(:,1));
mean_X_D_phi = gamma + (mean_XD_initial_common - gamma) .* exp(-alpha .* mean_time_phi);

% Solve the linear mean state/costate two-point boundary problem by
% shooting from two trial initial costates Pbar(0) = 0 and Pbar(0) = 1.
% Terminal condition: Pbar(T) = h_0 * Ybar(T) - h_1.
Y_shoot_phi = zeros(t_time+1, 2);
P_shoot_phi = zeros(t_time+1, 2);
Y_shoot_phi(1,:) = mean_YI_initial_common;
P_shoot_phi(1,:) = [0, 1];

for j = 1:t_time
    u_shoot_phi = -((1-delta_0).*P_shoot_phi(j,:) ...
        - g_1.*mean_X_D_phi(j) + xi_0.*R(j)) / g_0;

    Y_shoot_phi(j+1,:) = Y_shoot_phi(j,:) + dt.*( ...
        Q(j) + (1-delta_0).*u_shoot_phi ...
        - (D_0 - dd_0.*R(j)) - pi_0.*mean_X_D_phi(j) ...
        + epsilon.*Y_shoot_phi(j,:));

    P_shoot_phi(j+1,:) = P_shoot_phi(j,:) - dt.*( ...
        c_0.*Y_shoot_phi(j,:) - c_1 + epsilon.*R(j) ...
        + epsilon.*P_shoot_phi(j,:));
end

terminal_residual_phi = P_shoot_phi(end,:) ...
    - h_0.*Y_shoot_phi(end,:) + h_1;
P0_mean_phi = -terminal_residual_phi(1) / ...
    (terminal_residual_phi(2) - terminal_residual_phi(1));

mean_Y_I_phi = Y_shoot_phi(:,1) + P0_mean_phi.*( ...
    Y_shoot_phi(:,2) - Y_shoot_phi(:,1));
Panic_buying_mean_phi = (pi_0.*mean_X_D_phi - epsilon.*mean_Y_I_phi).';

% All five phi_0 scenarios have the same mean-field PBD trajectory.
Panic_buying_phi0 = Panic_buying_mean_phi;
Panic_buying_phi2 = Panic_buying_mean_phi;
Panic_buying_phi4 = Panic_buying_mean_phi;
Panic_buying_phi6 = Panic_buying_mean_phi;
Panic_buying_phi8 = Panic_buying_mean_phi;

% =====================================================================
% Cumulative PBDV across retailers for each phi_0 (Figure 1, right).
%
% Retailer PBD_i(t) = pi_0*mean_X_D(t) - epsilon*Y_i(t).
% Therefore cross-retailer PBDV(t) = epsilon^2 * Var(Y_i(t)).
% We plot cumulative PBDV(t) = integral_0^t PBDV(s) ds.
% The variance is NOT multiplied by phi_0: phi_0 is the penalty coefficient.
%
% IMPORTANT: The original Y_Graph contains replications of only one
% individual retailer, not simultaneous trajectories for all N retailers.
% For a well-defined population PBDV, compute the covariance of the
% individual deviations in the linear mean-field model instead.
% This is the theoretical cross-retailer variance, not an artificial
% modification of the common population mean PBD trajectory.
%
% The initial cross-retailer standard deviations (1.5 for demand and
% 1.0 for inventory) are those used in the original initialization above.
% Initial demand and inventory draws are independent.
%
% Deviation dynamics:
%   dx = -alpha*x*dt + beta*dW
%   dy = [epsilon-lambda/g_0]*y*dt + [(g_1-eta)/g_0]*x*dt
% where x = X_Di - mean_X_D and y = Y_i - mean_Y_I.
%
% lambda and eta satisfy their individual terminal-value equations,
% integrated BACKWARD from t=T, with lambda(T)=h_0 and eta(T)=0.
% This is separate from (and does not modify) the existing simulations.
% =====================================================================
phi_values_PBDV = [0 3 6 9 12];
cumulative_PBDV = zeros(t_time+1, numel(phi_values_PBDV));
instantaneous_PBDV = zeros(t_time+1, numel(phi_values_PBDV));

for scenario_PBDV = 1:numel(phi_values_PBDV)
    phi_for_PBDV = phi_values_PBDV(scenario_PBDV);

    % Solve individual Riccati and cross-state coefficients backward.
    % z(1)=lambda, z(2)=eta. Terminal conditions: [h_0; 0].
    F_PBDV_coeff = @(s,z) [ ...
        z(1)^2/g_0 - 2*epsilon*z(1) - c_0 - phi_for_PBDV*epsilon^2; ...
        (alpha-epsilon+z(1)/g_0)*z(2) - (g_1/g_0)*z(1) ];
    [~, coefficients_reverse] = ode45(F_PBDV_coeff, ...
        flipud(mean_time_phi), [h_0; 0]);
    coefficients_forward = flipud(coefficients_reverse);
    lambda_for_PBDV = coefficients_forward(:,1);
    eta_for_PBDV = coefficients_forward(:,2);

    % Cross-retailer second moments of demand/inventory deviations.
    var_demand_PBDV = zeros(t_time+1,1);
    cov_demand_inventory_PBDV = zeros(t_time+1,1);
    var_inventory_PBDV = zeros(t_time+1,1);
    var_demand_PBDV(1) = 1.5^2;
    var_inventory_PBDV(1) = 1.0^2;
    cov_demand_inventory_PBDV(1) = 0;

    for j = 1:t_time
        a_dev = epsilon - lambda_for_PBDV(j)/g_0;
        b_dev = (g_1 - eta_for_PBDV(j))/g_0;

        var_demand_PBDV(j+1) = var_demand_PBDV(j) + dt*( ...
            -2*alpha*var_demand_PBDV(j) + beta^2);
        cov_demand_inventory_PBDV(j+1) = ...
            cov_demand_inventory_PBDV(j) + dt*( ...
            (a_dev-alpha)*cov_demand_inventory_PBDV(j) ...
            + b_dev*var_demand_PBDV(j));
        var_inventory_PBDV(j+1) = var_inventory_PBDV(j) + dt*( ...
            2*a_dev*var_inventory_PBDV(j) ...
            + 2*b_dev*cov_demand_inventory_PBDV(j));
    end

    % Across-retailer PBDV and its time integral; no phi_0 multiplier.
    instantaneous_PBDV(:,scenario_PBDV) = ...
        epsilon^2 * var_inventory_PBDV;
    cumulative_PBDV(:,scenario_PBDV) = ...
        cumtrapz(mean_time_phi, instantaneous_PBDV(:,scenario_PBDV));
end

fprintf('\nCumulative cross-retailer PBDV over [0,T]:\n');
for scenario_PBDV = 1:numel(phi_values_PBDV)
    fprintf('phi_0 = %g: %.6f\n', phi_values_PBDV(scenario_PBDV), ...
        cumulative_PBDV(end,scenario_PBDV));
end

% Figure 1: original five-curve phi_0 style in ONE dual-y-axis panel.
% LEFT y-axis: cumulative PBDV for phi_0 = 0, 3, 6, 9, 12.
% RIGHT y-axis: the common mean PBD trajectory (black line).
% The mean PBD trajectory is identical for all five phi_0 values.
figure(1)
clf
phi_colors_fig1 = lines(5);  % Match MATLAB's original five-color sequence.

% Left y-axis: cumulative PBDV over the planning horizon.
yyaxis left
h_cumulative = gobjects(5,1);
h_cumulative(1) = plot(mean_time_phi,cumulative_PBDV(:,1),':', ...
    'Color',phi_colors_fig1(1,:),'LineWidth',1.5);
hold on
h_cumulative(2) = plot(mean_time_phi,cumulative_PBDV(:,2),'-.', ...
    'Color',phi_colors_fig1(2,:),'LineWidth',1.0);
h_cumulative(3) = plot(mean_time_phi,cumulative_PBDV(:,3),'--', ...
    'Color',phi_colors_fig1(3,:),'LineWidth',1.0);
h_cumulative(4) = plot(mean_time_phi,cumulative_PBDV(:,4),':', ...
    'Color',phi_colors_fig1(4,:),'LineWidth',1.0);
h_cumulative(5) = plot(mean_time_phi,cumulative_PBDV(:,5),'-', ...
    'Color',phi_colors_fig1(5,:),'LineWidth',1.0);
i_PBDV = ylabel('Cumulative PBDV across retailers');
set(i_PBDV,'interpreter','Latex');
ylim([0 1.05*max(cumulative_PBDV(:))]);

% Right y-axis: one black PBD line represents the common mean path.
yyaxis right
h_PBD = plot(span,Panic_buying_mean_phi,'k-','LineWidth',1.5);
i1 = ylabel(['panic buying demand']);
set(i1,'interpreter','Latex');

% Explicitly distinguish left-axis phi_0 series from right-axis PBD.
% Five phi_0 entries refer to cumulative PBDV; PBD is the black line.
i2 = legend([h_cumulative(:); h_PBD], ...
    '$\phi_0=0$ (left)','$\phi_0=3$ (left)', ...
    '$\phi_0=6$ (left)','$\phi_0=9$ (left)', ...
    '$\phi_0=12$ (left)','Opt. Avg. PBD (right)');
set(i2,'interpreter','Latex','Location','southeast');
i4 = xlabel(['time']);
set(i4,'interpreter','Latex');
set(gca,'FontSize',12);
set(i1,'FontSize',14);
set(i_PBDV,'FontSize',14);
set(i2,'FontSize',12);
set(i4,'FontSize',14);
ylim([3 8]);                % Applies to RIGHT axis only.
ax_fig1 = gca;
ax_fig1.YAxis(1).Color = [0 0 0];  % Left y-axis: black.
ax_fig1.YAxis(2).Color = [0 0 0];  % Right y-axis: black.
set(i_PBDV,'Color',[0 0 0]);   % Left y-axis label: black.
set(i1,'Color',[0 0 0]);       % Right y-axis label: black.
hold off
span_u=span;
span_u(t_time+1,:)=[];



phi_0=1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
delta_0=0;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end




for k=1:N


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
delta_0=0;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end



mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta0=mean(u_Graph);
Y_bar_Graph_delta0=mean(Y_Graph);
Panic_buying_delta0=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta0;
end

for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
delta_0=0.1;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end


mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta1=mean(u_Graph);
Y_bar_Graph_delta1=mean(Y_Graph);
Panic_buying_delta1=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta1;

end

for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
delta_0=0.2;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end


mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta2=mean(u_Graph);
Y_bar_Graph_delta2=mean(Y_Graph);
Panic_buying_delta2=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta2;
end


for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
delta_0=0.3;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end


mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta3=mean(u_Graph);
Y_bar_Graph_delta3=mean(Y_Graph);
Panic_buying_delta3=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta3;
end

for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
delta_0=0.4;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
%    X_D_Ini=normrnd(X_D_ini_mean,1.5);
%    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end


mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end
span=time/t_time;
flip_span=flip(span);
F_lambda_bar=@(t,lambda_bar)((1-delta_0).^2./g_0.*lambda_bar.*lambda_bar-2.*epsilon.*lambda_bar-c_0);
[t,lambda_bar]=ode45(F_lambda_bar,span,h_0);
lambda_bar=flip(lambda_bar);

F_lambda=@(t,lambda)(lambda.*lambda./g_0-2.*epsilon.*lambda-c_0-phi_0*epsilon^2);
[t,lambda]=ode45(F_lambda,span,h_0);
lambda=flip(lambda);

for t=1:t_time+1
eta_epsilon(t)=alpha-epsilon+(-1+delta_0)^2/g_0*lambda_bar(t);
eta_bar(t)=(exp(-T*eta_epsilon(t))*(exp(span(t)*eta_epsilon(t))-exp(T*eta_epsilon(t)))*lambda_bar(t)*(g_0*pi+(-1+delta_0)*g_1))/...
    (g_0*(alpha-epsilon)+(-1+delta_0)^2*lambda_bar(t));
nu_epsilon(t)=Q(t)-(1-delta_0)*xi_0*R(t)/g_0-(D_0-dd_0*R(t));
nu_bar(t)=(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1...
    -exp((span(t)-T)*(eta_epsilon(t)-alpha))*(R(t)*epsilon+nu_epsilon(t)*lambda_bar(t)+alpha*gamma*eta_bar(t)-c_1+(eta_epsilon(t)-alpha)*h_1))/(eta_epsilon(t)-alpha);
eta(t)=-(-1+exp((span(t)-T)*(g_0*(alpha-epsilon)+lambda(t))/g_0))*lambda(t)*g_1/(g_0*(alpha-epsilon)+lambda(t));
end

Y_bar(1)=mean(X_I(:,1));
Y(1)=X_I(1,1);

t=1;


for t=1:t_time
P_bar(t)=(lambda_bar(t)*Y_bar(t)+eta_bar(t)*mean_X_D(t)+nu_bar(t));
u_bar(t)=-((1-delta_0)*P_bar(t)-g_1*mean_X_D(t)+xi_0*R(t))/g_0;
dY_bar(t)=(Q(t)+(1-delta_0)*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y_bar(t)))*dt;
Y_bar(t+1)=Y_bar(t)+dY_bar(t);
nu_epsilon_2(t)=Q(t)-(-delta_0*P_bar(t)+xi_0*R(t))/g_0+(delta_0*(1-delta_0)*P_bar(t)+delta_0*g_1*mean_X_D(t)+delta_0*xi_0*R(t))/g_0-(D_0-dd_0*R(t))-pi_0*mean_X_D(t);
nu(t)=1/(g_0*epsilon-lambda(t))*(-g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-c_1-phi_0*epsilon^2*Y_bar(t)) ...
   + exp(-(span(t)-T)*(g_0*epsilon-lambda(t))/g_0)*(-g_0*c_1+(-g_0*epsilon+lambda(t))*h_1+g_0*(epsilon*R(t)+nu_epsilon_2(t)*lambda(t)+alpha*gamma*eta(t)-phi_0*epsilon^2*Y_bar(t))));
P(t)=lambda(t)*Y(t)+eta(t)*X_D(1,t)+nu(t);
u(t)=-(P(t)-delta_0*P_bar(t)-g_1*X_D(1,t)+xi_0*R(t))/g_0;
dY(t)=(Q(t)+u(t)-delta_0*u_bar(t)-(D_0-dd_0*R(t))-(pi_0*mean_X_D(t)-epsilon*Y(t)))*dt;
Y(t+1)=Y(t)+dY(t);
end
Y_Graph(k,:)=Y(:);
u_Graph(k,:)=u(:);
u_bar_Graph_delta4=mean(u_Graph);
Y_bar_Graph_delta4=mean(Y_Graph);
Panic_buying_delta4=pi_0*mean_X_D-epsilon*Y_bar_Graph_delta4;
end


span_u=span;
span_u(t_time+1,:)=[];


figure(2)
plot(span,Panic_buying_delta0,':','LineWidth',1.5)
hold on
plot(span,Panic_buying_delta1,'-.','LineWidth',1.0)
hold on
plot(span,Panic_buying_delta2,'--','LineWidth',1.0)
hold on
plot(span,Panic_buying_delta3,':','LineWidth',1.0)
hold on
plot(span,Panic_buying_delta4,'-','LineWidth',1.0)
hold on



i1=ylabel(['panic buying demand']);
set(i1,'interpreter','Latex');
i2=legend('$\delta_0=0$','$\delta_0=0.1$','$\delta_0=0.2$','$\delta_0=0.3$','$\delta_0=0.4$')
set(i2,'interpreter','Latex','Location','southeast');
i4=xlabel(['time']);
set(i4,'interpreter','Latex');
% Figure formatting only: larger font sizes for publication readability.
set(gca,'FontSize',12);
set(i1,'FontSize',14);
set(i2,'FontSize',12);
set(i4,'FontSize',14);
ylim([3 8])
span_u=span;
span_u(t_time+1,:)=[];

% Check all ten curves use the same original simulated initial PBD.
initial_PBD_all = [Panic_buying_phi0(1), Panic_buying_phi2(1), ...
    Panic_buying_phi4(1), Panic_buying_phi6(1), Panic_buying_phi8(1), ...
    Panic_buying_delta0(1), Panic_buying_delta1(1), ...
    Panic_buying_delta2(1), Panic_buying_delta3(1), Panic_buying_delta4(1)];
initial_PBD_common = pi_0*mean_XD_initial_common - epsilon*mean_YI_initial_common;
assert(all(abs(initial_PBD_all - initial_PBD_common) < 1e-9), ...
    'Figure 1 and Figure 2 do not share the same initial PBD.');
fprintf('Initial PBD for all phi_0 and delta_0 curves: %.12g\n', initial_PBD_common);
