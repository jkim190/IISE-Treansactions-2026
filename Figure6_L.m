clc
clear
N=100; % number of agents;
T=1;
t_time=100;
dt=T/t_time;
X_D_ini_mean=8; % X_D_0=10;
X_I_ini_mean=16;
alpha=1;
beta=0.25;
gamma=X_D_ini_mean+1;
delta_0=0.1;
c_0=1;
c_1=0.25*c_0;
h_0=c_0*1.5;
h_1=0.5*h_0;
g_0=c_0*3;
g_1=g_0*0.9;
xi_0=0.8;
pi_0=0.75;
D_0=20;
dd_0=0.2;
phi_0=1;





for k=1:N

obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
    X_D_Ini=normrnd(X_D_ini_mean,1.5);
    X_I_Ini=normrnd(X_I_ini_mean,1.0);
    X_D(i,:)=  X_D_Ini+paths(:,:,i);
    X_I(i,:)=X_I_Ini;
end


mean_X_D=mean(X_D);

for t=1:t_time+1
Q(t,1)=8+0.75*cos(5*pi*T/t_time*t);
R(t,1)=10+0.5*sin(5*pi*T/t_time*t);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
epsilon=0;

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
u_bar_Graph=mean(u_Graph);
Y_bar_Graph_epsilon0=mean(Y_Graph);

end

for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
epsilon=0.2;

obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
    X_D_Ini=normrnd(X_D_ini_mean,1.5);
    X_I_Ini=normrnd(X_I_ini_mean,1.0);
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
u_bar_Graph=mean(u_Graph);
Y_bar_Graph_epsilon2=mean(Y_Graph);

end

for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
epsilon=0.3;

obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
    X_D_Ini=normrnd(X_D_ini_mean,1.5);
    X_I_Ini=normrnd(X_I_ini_mean,1.0);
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
u_bar_Graph=mean(u_Graph);
Y_bar_Graph_epsilon3=mean(Y_Graph);

end


for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
epsilon=0.4;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
    X_D_Ini=normrnd(X_D_ini_mean,1.5);
    X_I_Ini=normrnd(X_I_ini_mean,1.0);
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
u_bar_Graph=mean(u_Graph);
Y_bar_Graph_epsilon4=mean(Y_Graph);

end


for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
epsilon=0.3;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
    X_D_Ini=normrnd(X_D_ini_mean,1.5);
    X_I_Ini=normrnd(X_I_ini_mean,1.0);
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
u_bar_Graph=mean(u_Graph);
Y_bar_Graph_epsilon3=mean(Y_Graph);

end

for k=1:N



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
epsilon=0.1;
obj = sdemrd(alpha, gamma-X_D_ini_mean, 0 , beta);
[paths,time,z] = simulate(obj,t_time,ntrials=N);


for i = 1: N
    X_D_Ini=normrnd(X_D_ini_mean,1.5);
    X_I_Ini=normrnd(X_I_ini_mean,1.0);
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
u_bar_Graph=mean(u_Graph);
Y_bar_Graph_epsilon1=mean(Y_Graph);

end

figure(1)
plot(span,Y_bar_Graph_epsilon0,':','LineWidth',1.5)
hold on
plot(span,Y_bar_Graph_epsilon1,'-.','LineWidth',1.0)
hold on
plot(span,Y_bar_Graph_epsilon2,'--','LineWidth',1.0)
hold on
plot(span,Y_bar_Graph_epsilon3,':','LineWidth',1.0)
hold on
plot(span,Y_bar_Graph_epsilon4,'-','LineWidth',1)
hold on


i1=ylabel(['$\overline{Y}_I(t)$']);
set(i1,'interpreter','Latex');
i2=legend('$\epsilon=0$','$\epsilon=0.1$','$\epsilon=0.2$','$\epsilon=0.3$','$\epsilon=0.4$')
set(i2,'interpreter','Latex');
i4=xlabel(['time']);
set(i4,'interpreter','Latex');
ylim([0 20])
span_u=span;
span_u(t_time+1,:)=[];



