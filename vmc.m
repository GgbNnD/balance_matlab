clc;
clear;
close all;
% syms theta alpha gamma real
% syms l1 l2 l3 l4 l5 l6 real
syms theta
OA = 108.89;
OD = 238.0;
CD = 57.0;
AC = 244.0;
DE = 235.0;
l3 = CD;
l4 = OD;
l5 = DE;
l6 = OA;
gamma = pi/4;

x_d = l4*cos(theta);
y_d = -l4*sin(theta);
% ac = sqrt(l1^2+l2^2-2*l1*l2*cos(alpha));
ac = AC;
ad = sqrt(l4^2+l6^2-2*l4*l6*cos(theta+gamma));
ado = acos((l4^2+ad^2-l6^2)/(2*l4*ad));
adc = acos((l3^2+ad^2-ac^2)/(2*l3*ad));
x_c = x_d+l3*cos(pi-theta-ado-adc);
y_c = y_d+l3*sin(pi-theta-ado-adc);
y_e = (l3*y_d-l5*(y_c - y_d))/l3;
x_e = (l3*x_d-l5*(x_c - x_d))/l3;
L = sqrt(x_e^2+y_e^2);
beta = atan2(-x_e,-y_e);

angle = 0.2:pi/2/100:pi/3;
X = [L;beta];
J = jacobian(X,theta);
J = subs(J,theta,angle);
figure;
plot(angle,J(1,:));
figure;
plot(angle,J(2,:));

L = subs(L,theta,angle);
beta = subs(beta,theta,angle);
figure;
plot(angle,L);
figure;
plot(angle,beta);
% disp(J)