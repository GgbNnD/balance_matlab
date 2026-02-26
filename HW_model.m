clc;
clear;
close all;

syms b1 b2
b1 = 0;
b2 = 0;
syms F N_c M 
syms d_x dd_x x
eq1 = F - N_c - b1*d_x == M*dd_x;
syms N_l m l
syms theta d_theta dd_theta
eq2 = N_l == m*(dd_x - dd_theta*l*cos(theta)+d_theta^2*l*sin(theta));
syms P_l g I
eq3 = P_l - m*g == -m*(dd_theta*l*sin(theta)+d_theta^2*l*cos(theta));
eq4 = P_l*l*sin(theta) + N_l*l*cos(theta) - b2*d_theta == I*dd_theta;
eq5 = N_c == N_l;

eqs = [eq1 eq2 eq3 eq4 eq5];
unknowns = [dd_x dd_theta N_c N_l P_l];
sol = solve(eqs,unknowns);

X = [x;d_x;theta;d_theta];
dX = [d_x;sol.dd_x;d_theta;sol.dd_theta];
u = [F];

A = subs(jacobian(dX,X),[d_x theta d_theta F],[0 0 0 0])
B = subs(jacobian(dX,u),[d_x theta d_theta F],[0 0 0 0])
% A =jacobian(dX,X)
% B = jacobian(dX,u)