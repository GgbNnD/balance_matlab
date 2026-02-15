clear; clc;

%% 1. 定义符号变量 (Variables Definition)

% --- 系统参数 (System Parameters) ---
syms R_w real       % Q: 驱动轮半径 (Drive wheel radius)
syms R_l real       % Q: 驱动轮半轮距 (Half track width)
syms l_l l_r real   % Q: 左右腿长 (Leg lengths)
syms l_w_l l_w_r real % Q: 驱动轮到腿部质心距离 (Distance from wheel to leg COM)
syms l_b_l l_b_r real % Q: 腿部质心到机体(髋关节)距离 (Distance from leg COM to hip)
syms l_c real       % Q: 机体质心到髋关节距离 (Distance from body COM to hip)
syms m_w real       % Q: 驱动轮质量 (Wheel mass) - User orig: m_l/m_r
syms m_leg real     % Q: 腿部质量 (Leg mass) - HTML: m_l, User orig: m_leg
syms m_b real       % Q: 机体质量 (Body mass) - User orig: M
syms I_w real       % Q: 驱动轮转动惯量 (Wheel inertia)
syms I_leg real     % Q: 腿部转动惯量 (Leg inertia) - HTML: I_l
syms I_b real       % Q: 机体转动惯量 (Body inertia)
syms I_z real       % Q: 机器人绕Z轴转动惯量 (Robot Z-axis inertia)
syms g real         % Q: 重力加速度 (Gravity)

% --- 广义坐标与状态变量 (Coordinates & States) ---
syms theta_l_l(t) theta_l_r(t) theta_b(t) theta_w_l(t) theta_w_r(t)
% % 机体水平位移
% s_b = s + l_l/2*sin(theta_l_l) + l_r/2*sin(theta_l_r);
% % 驱动轮转角
% theta_w_l = (s_b - R_l*phi - l_l*sin(theta_l_l))/R_w;
% theta_w_r = (s_b + R_l*phi - l_r*sin(theta_l_r))/R_w;
% 平均位移
s = (R_w / 2) * (theta_w_l + theta_w_r);
% 机体高度
h_b = (l_l / 2) * cos(theta_l_l) + (l_r / 2) * cos(theta_l_r);
% 腿部质心水平位置
s_l_l = R_w * theta_w_l + l_w_l * sin(theta_l_l);
s_l_r = R_w * theta_w_r + l_w_r * sin(theta_l_r);
% 腿部质心垂直位置
h_l_l = h_b - l_b_l * cos(theta_l_l);
h_l_r = h_b - l_b_r * cos(theta_l_r);
% 偏航角
phi = R_w/(2*R_l)*(-theta_w_l+theta_w_r)-l_l/(2*R_l)*sin(theta_l_l)+l_r/(2*R_l)*sin(theta_l_r);
% 机体水平运动
s_b = R_w/2*(theta_w_l+theta_w_r)+l_l/2*sin(theta_l_l)+l_r/2*sin(theta_l_r);

% --- 力与力矩 (Forces & Torques) ---
% T_lw_i: 轮腿驱动力矩 (Torque wheel-leg)
syms T_lw_l T_lw_r real
% T_bl_i: 身腿驱动力矩 (Torque body-leg)
syms T_bl_l T_bl_r real
% f_i: 地面摩擦力 (Ground friction)
syms f_l f_r real
% F_ws_i: 轮腿水平作用力 (Force wheel-leg horizontal)
syms F_ws_l F_ws_r real
% F_wh_i: 轮腿垂直作用力 (Force wheel-leg vertical)
syms F_wh_l F_wh_r real
% F_bs_i: 身腿水平作用力 (Force body-leg horizontal)
syms F_bs_l F_bs_r real
% F_bh_i: 身腿垂直作用力 (Force body-leg vertical)
syms F_bh_l F_bh_r real

%% 动力学 (Dynamics)

% (3.1) 左右驱动轮平动
eq1 = m_w * R_w * diff(theta_w_l,t,2) == f_l - F_ws_l;
eq2 = m_w * R_w * diff(theta_w_r,t,2) == f_r - F_ws_r;

% (3.2) 左右驱动轮转动
eq3 = I_w * diff(theta_w_l,t,2) == T_lw_l - f_l * R_w;
eq4 = I_w * diff(theta_w_r,t,2) == T_lw_r - f_r * R_w;

% (3.3) 左右腿平动 (水平)
eq5 = m_leg * diff(s_l_l,t,2) == F_ws_l - F_bs_l;
eq6 = m_leg * diff(s_l_r,t,2) == F_ws_r - F_bs_r;

% (3.4) 左右腿平动 (垂直)
eq7 = m_leg * diff(h_l_l,t,2) == F_wh_l - F_bh_l - m_leg * g;
eq8 = m_leg * diff(h_l_r,t,2) == F_wh_r - F_bh_r - m_leg * g;

% (3.5) 左右腿转动
eq9 = I_leg * diff(theta_l_l,t,2) == (F_wh_l * l_w_l + F_bh_l * l_b_l) * sin(theta_l_l) ...
    - (F_ws_l * l_w_l + F_bs_l * l_b_l) * cos(theta_l_l) ...
    - T_lw_l + T_bl_l;
eq10 = I_leg * diff(theta_l_r,t,2) == (F_wh_r * l_w_r + F_bh_r * l_b_r) * sin(theta_l_r) ...
    - (F_ws_r * l_w_r + F_bs_r * l_b_r) * cos(theta_l_r) ...
    - T_lw_r + T_bl_r;

% (3.6) 机体平动 (水平)
eq11 = m_b * diff(s_b,t,2) == F_bs_l + F_bs_r;

% (3.7) 机体平动 (垂直)
eq12 = m_b * diff(h_b,t,2) == F_bh_l + F_bh_r - m_b * g;

% (3.8) 机体转动
% HTML: I_b*dd_theta_b = -(T_bl_l+T_bl_r) - (F_bs_l+F_bs_r)*l_c*cos(theta_b) + (F_bh_l+F_bh_r)*l_c*sin(theta_b)
eq13 = I_b * diff(theta_b,t,2) == -(T_bl_l + T_bl_r) ...
    - (F_bs_l + F_bs_r) * l_c * cos(theta_b) ...
    + (F_bh_l + F_bh_r) * l_c * sin(theta_b);

% (3.9) 机器人整体偏航方向旋转
eq14 = I_z * diff(phi,t,2) == (-f_l + f_r) * R_l;

% (3.10) 左右腿支持力相等假设 (Optional constraint for WBR model, used in some solvers)
eq15 = F_wh_l == F_wh_r;

%% AB矩阵求解
syms theta_l_l0 theta_l_r0 theta_b0 theta_w_l0 theta_w_r0 real
syms d_theta_l_l d_theta_l_r d_theta_b d_theta_w_l d_theta_w_r real
syms dd_theta_l_l dd_theta_l_r dd_theta_b dd_theta_w_l dd_theta_w_r real
eqs = [eq1 eq2 eq3 eq4 eq5 eq6 eq7 eq8 eq9 eq10 eq11 eq12 eq13 eq14 eq15];
eqs = subs(eqs, [diff(theta_l_l,t,2), diff(theta_l_r,t,2), diff(theta_b,t,2), diff(theta_w_l,t,2), diff(theta_w_r,t,2), diff(theta_l_l,t), diff(theta_l_r,t), diff(theta_b,t), diff(theta_w_l,t), diff(theta_w_r,t), theta_l_l, theta_l_r, theta_b, theta_w_l, theta_w_r], [dd_theta_l_l, dd_theta_l_r, dd_theta_b, dd_theta_w_l, dd_theta_w_r,d_theta_l_l, d_theta_l_r, d_theta_b, d_theta_w_l, d_theta_w_r, theta_l_l0, theta_l_r0, theta_b0, theta_w_l0, theta_w_r0]);
eqs = subs(eqs,[sin(theta_l_l0) sin(theta_l_r0) sin(theta_b0)], [theta_l_l0 theta_l_r0 theta_b0]);
eqs = subs(eqs,[cos(theta_l_l0) cos(theta_l_r0) cos(theta_b0)], [1 1 1]);
eqs = subs(eqs,[theta_l_l0^2 theta_l_r0^2 theta_b0^2], [0 0 0]);
eqs = subs(eqs,[d_theta_l_l^2 d_theta_l_r^2 d_theta_b^2], [0 0 0]);
eqs = subs(eqs,[d_theta_l_l*theta_l_l0 d_theta_l_r*theta_l_r0 d_theta_b*theta_b0 ], [0 0 0]);
unknowns = [dd_theta_l_l, dd_theta_l_r, dd_theta_b ,dd_theta_w_l, dd_theta_w_r, F_ws_l, F_ws_r, F_wh_l, F_wh_r, F_bs_l, F_bs_r, F_bh_l, F_bh_r, f_l, f_r];
disp(transpose(eqs))
sol = solve(eqs, unknowns);
disp("求解完成")
disp(sol)
%%
% 状态向量
syms s0 d_s phi0 d_phi
eqn1 = s0 == (R_w / 2) * (theta_w_l0 + theta_w_r0);
eqn2 = d_s == (R_w / 2) * (d_theta_w_l + d_theta_w_r);
eqn3 = phi0 == R_w/(2*R_l)*(-theta_w_l0+theta_w_r0)-l_l/(2*R_l)*theta_l_l0+l_r/(2*R_l)*theta_l_r0;
eqn4 = d_phi == R_w/(2*R_l)*(-d_theta_w_l+d_theta_w_r)-l_l/(2*R_l)*d_theta_l_l+l_r/(2*R_l)*d_theta_l_r;
eqns = [eqn1 eqn2 eqn3 eqn4];
unknownns = [theta_w_l0 theta_w_r0 d_theta_w_l d_theta_w_r];
soln = solve(eqns,unknownns);
disp("求解完成")
dd_s = (R_w / 2) * (sol.dd_theta_w_l + sol.dd_theta_w_r);
dd_phi = R_w/(2*R_l)*(-sol.dd_theta_w_l+sol.dd_theta_w_r)-l_l/(2*R_l)*(sol.dd_theta_l_l)+l_r/(2*R_l)*(sol.dd_theta_l_r);
X = [s0; d_s; phi0; d_phi; theta_l_l0 ;d_theta_l_l; theta_l_r0 ;d_theta_l_r ;theta_b0 ;d_theta_b];
dX = [d_s; dd_s; d_phi; dd_phi; d_theta_l_l; sol.dd_theta_l_l; d_theta_l_r; sol.dd_theta_l_r; d_theta_b; sol.dd_theta_b];
dX = subs(dX,[theta_w_l0 theta_w_r0 d_theta_w_l d_theta_w_r],[soln.theta_w_l0 soln.theta_w_r0 soln.d_theta_w_l soln.d_theta_w_r]);
u = [T_lw_l; T_lw_r; T_bl_l; T_bl_r];

A = subs(jacobian(dX,X),[d_s; phi0; d_phi; theta_l_l0 ;d_theta_l_l; theta_l_r0 ;d_theta_l_r ;theta_b0 ;d_theta_b ;T_lw_l; T_lw_r; T_bl_l; T_bl_r],[0;0;0;0;0;0;0;0;0;0;0;0;0]);
A = simplify(A);
B = subs(jacobian(dX,u),[d_s; phi0; d_phi; theta_l_l0 ;d_theta_l_l; theta_l_r0 ;d_theta_l_r ;theta_b0 ;d_theta_b ;T_lw_l; T_lw_r; T_bl_l; T_bl_r],[0;0;0;0;0;0;0;0;0;0;0;0;0]);
B = simplify(B);

disp("A:");
disp(A);
disp("B:");
disp(B);