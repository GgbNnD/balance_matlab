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
syms theta_l_l theta_l_r theta_b theta_w_l theta_w_r real
syms d_theta_l_l d_theta_l_r  d_theta_b d_theta_w_l d_theta_w_r real
syms dd_theta_l_l dd_theta_l_r  dd_theta_b dd_theta_w_l dd_theta_w_r real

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

%% 3.2 方程求解 (Equations 3.11-3.15)
eq_3_11 = (I_w*l_l/R_w + m_w*R_w*l_l + m_leg*R_w*l_b_l)*dd_theta_w_l ...
	+ (m_leg*l_w_l*l_b_l - I_leg)*dd_theta_l_l ...
	+ (m_leg*l_w_l + m_b*l_l/2)*g*theta_l_l ...
	+ T_bl_l - T_lw_l*(1 + l_l/R_w) == 0;

eq_3_12 = (I_w*l_r/R_w + m_w*R_w*l_r + m_leg*R_w*l_b_r)*dd_theta_w_r ...
	+ (m_leg*l_w_r*l_b_r - I_leg)*dd_theta_l_r ...
	+ (m_leg*l_w_r + m_b*l_r/2)*g*theta_l_r ...
	+ T_bl_r - T_lw_r*(1 + l_r/R_w) == 0;

eq_3_13 = -(m_w*R_w^2 + I_w + m_leg*R_w^2 + m_b*R_w^2/2)*dd_theta_w_l ...
	-(m_w*R_w^2 + I_w + m_leg*R_w^2 + m_b*R_w^2/2)*dd_theta_w_r ...
	-(m_leg*R_w*l_w_l + m_b*R_w*l_l/2)*dd_theta_l_l ...
	-(m_leg*R_w*l_w_r + m_b*R_w*l_r/2)*dd_theta_l_r ...
	+ T_lw_l + T_lw_r == 0;

eq_3_14 = (m_w*R_w*l_c + I_w*l_c/R_w + m_leg*R_w*l_c)*dd_theta_w_l ...
	+ (m_w*R_w*l_c + I_w*l_c/R_w + m_leg*R_w*l_c)*dd_theta_w_r ...
	+ m_leg*l_w_l*l_c*dd_theta_l_l + m_leg*l_w_r*l_c*dd_theta_l_r ...
	- I_b*dd_theta_b + m_b*g*l_c*theta_b ...
	- (T_lw_l + T_lw_r)*l_c/R_w - (T_bl_l + T_bl_r) == 0;

eq_3_15 = ((I_z*R_w)/(2*R_l) + I_w*R_l/R_w)*dd_theta_w_l ...
	- ((I_z*R_w)/(2*R_l) + I_w*R_l/R_w)*dd_theta_w_r ...
	+ (I_z*l_l)/(2*R_l)*dd_theta_l_l - (I_z*l_r)/(2*R_l)*dd_theta_l_r ...
	- T_lw_l*R_l/R_w + T_lw_r*R_l/R_w == 0;

eqs = [eq_3_11; eq_3_12; eq_3_13; eq_3_14; eq_3_15];
unknowns = [dd_theta_w_l; dd_theta_w_r; dd_theta_l_l; dd_theta_l_r; dd_theta_b];
sol = solve(eqs, unknowns);

%%
dmat = [sol.dd_theta_w_l sol.dd_theta_w_r sol.dd_theta_l_l sol.dd_theta_l_r sol.dd_theta_b];

J_A = jacobian(dmat,[theta_l_l,theta_l_r,theta_b]);
J_B = jacobian(dmat,[T_lw_l,T_lw_r,T_bl_l,T_bl_r]);


A = sym('A',[10 10]);
B = sym('B',[10 4]);

for p = 5:2:9
    A_index = (p - 3)/2;
    A(2,p) = R_w*(J_A(1,A_index) + J_A(2,A_index))/2;
    A(4,p) = (R_w*(- J_A(1,A_index) + J_A(2,A_index)))/(2*R_l) - (l_l*J_A(3,A_index))/(2*R_l) + (l_r*J_A(4,A_index))/(2*R_l);
    for q = 6:2:10
        A(q,p) = J_A(q/2,A_index);
    end
end

for r = 1:10
    if rem(r,2) == 0
        A(r,1) = 0; A(r,2) = 0; A(r,3) = 0; A(r,4) = 0; A(r,6) = 0; A(r,8) = 0; A(r,10) = 0;
    else
        A(r,:) = zeros(1,10);
        A(r,r+1) = 1;
    end
end

for h = 1:4
    B(2,h) = R_w*(J_B(1,h) + J_B(2,h))/2;
    B(4,h) = (R_w*(- J_B(1,h) + J_B(2,h)))/(2*R_l) - (l_l*J_B(3,h))/(2*R_l) + (l_r*J_B(4,h))/(2*R_l);
    for f = 6:2:10
        B(f,h) = J_B(f/2,h);
    end
end

for e = 1:2:9
    B(e,:) = zeros(1,4);
end

disp("A:");
disp(A);
disp("B:");
disp(B);