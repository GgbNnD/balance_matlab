clear;
clc;

syms x(t) theta(t) phi(t)
syms T T_p N P N_M P_M N_f real
syms R L L_M l m_w m_p M I_w I_p I_M g real

eq1 = m_w*diff(x,t,2) == N_f - N;
eq2 = I_w * diff(x,t,2)/R == T - N_f*R;

eq3 = N - N_M == m_p*diff(x+L*sin(theta),t,2);
eq4 = P - P_M - m_p*g == m_p*diff(L*cos(theta),t,2);
eq5 = I_p*diff(theta,t,2) == (P*L+P_M*L_M)*sin(theta) - (N*L+N_M*L_M)*cos(theta)-T+T_p;

eq6 = N_M == M*diff(x+(L+L_M)*sin(theta)-l*sin(phi),t,2);
eq7 = P_M - M*g == M*diff((L+L_M)*cos(theta)+l*cos(phi));
eq8 = I_M*diff(phi,t,2) == T_p + N_M*l*cos(phi)+P_M*l*sin(phi);

eq9 = diff(x,t,2) == (T-N*R)/(I_w/R + m_w*R);


syms theta0 d_theta dd_theta x0 d_x dd_x phi0 d_phi dd_phi real
eqs = [eq1 eq2 eq3 eq4 eq5 eq6 eq7 eq8];
eqs = subs(eqs,[diff(theta,t,2),diff(x,t,2),diff(phi,t,2),diff(theta,t),diff(x,t),diff(phi,t),theta,x,phi],[dd_theta,dd_x,dd_phi,d_theta,d_x,d_phi,theta0,x0,phi0]);
unkonwns = [dd_x dd_theta dd_phi N P N_M P_M N_f];
sol = solve(eqs,unkonwns);

X = [theta0 d_theta x0 d_x phi0 d_phi];
dX = [d_theta sol.dd_theta d_x sol.dd_x d_phi sol.dd_phi];
u = [T T_p];

A = subs(jacobian(dX,X),[theta0,d_theta,d_x,phi0,d_phi,T,T_p],[0,0,0,0,0,0,0]);
A = simplify(A);
B = subs(jacobian(dX,u),[theta0,d_theta,d_x,phi0,d_phi,T,T_p],[0,0,0,0,0,0,0]);
B = simplify(B);

disp("A:");
disp(A);
disp("B:");
disp(B);
