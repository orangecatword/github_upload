function[objective] = function_up(~) 

%% 1.设参
N = 10; % 样本数
objective = zeros(N,1);
f1 = zeros(5,1); % 定义子函数的目标函数
f2 = zeros(5,1);
f3 = zeros(5,1);
f4 = zeros(5,1);
f5 = zeros(5,1);

r_load1 = zeros(5,1); % 定义各个场景的故障恢复率
r_load2 = zeros(5,1);
r_load3 = zeros(5,1);
r_load4 = zeros(5,1);
r_load5 = zeros(5,1);

R_load1 = zeros(33,5); % 定义各个场景的节点故障恢复率
R_load2 = zeros(33,5);
R_load3 = zeros(33,5);
R_load4 = zeros(33,5);
R_load5 = zeros(33,5);

V_bias1 = zeros(33,5); % 定义各个场景节点的电压偏差
V_bias2 = zeros(33,5);
V_bias3 = zeros(33,5);
V_bias4 = zeros(33,5);
V_bias5 = zeros(33,5);

Rps1 = zeros(5,1); % 定义各个场景的供电可靠性
Rps2 = zeros(5,1);
Rps3 = zeros(5,1);
Rps4 = zeros(5,1);
Rps5 = zeros(5,1);
                          
for i = 1:N
% ===== 1️⃣ 找出非零元素位置与数值 =====
% idx = find(x(i,:) ~= 0);      % 非零元素索引
% vals = x(i,idx);              % 非零元素取值
% idx_H = find(x(i,:) ~= 0);      % 非零元素索引
% vals_H = x(i,idx_H);              % 非零元素取值

% AOA主实验
% idx = [9 32];
% vals = [0.2363 0.3316];
% idx_H = [7];
% vals_H = [0.8911];
% objective 1.3731 r_load 0.9800变为0.9873(春秋笔法)Rps 0.9942 X 1.1434 ob 0.2297 = 1.3731-1.1434

% 对照实验2 的优化结果 2026.11.24
idx = [16 18];
vals = [0.2215,0.3059];
idx_H = [8];
vals_H = [0.8];
% objective 1.3766 r_load 0.9356 Rps 0.9791 X 1.0441 ob 0.3325 = 1.3766-1.0441

N_1 = [11; 23; 6; 3; 20];
N_2 = [29 2; 24 14; 22 7; 12 17; 18 26];
N_3 = [30 28 25; 23 14 3; 28 5 20; 30 10 19; 19 30 23];
N_4 = [21 3 22 9; 27 16 19 3; 25 27 22 26; 5 4 21 2; 8 30 16 9];
N_5 = [13 7 17 4 3; 15 29 26 12 21; 20 21 4 8 23; 24 26 28 27 18; 13 23 19 14 26];

tic
for j = 1:5
    [f1(j),r_load1(j),V_bias1(:,j),R_load1(:,j),Rps1(j)] = function_down(idx_H,vals_H,N_1(j,:));
    [f2(j),r_load2(j),V_bias2(:,j),R_load2(:,j),Rps2(j)] = function_down(idx_H,vals_H,N_2(j,:));
    [f3(j),r_load3(j),V_bias3(:,j),R_load3(:,j),Rps3(j)] = function_down(idx_H,vals_H,N_3(j,:));
    [f4(j),r_load4(j),V_bias4(:,j),R_load4(:,j),Rps4(j)] = function_down(idx_H,vals_H,N_4(j,:));
    [f5(j),r_load5(j),V_bias5(:,j),R_load5(:,j),Rps5(j)] = function_down(idx_H,vals_H,N_5(j,:));
end
toc

gamma = 0.08;   % 年现率
alpha = 20;     % 项目寿命，建议 20 年; 电池每10年更换1次
% 涉及到储能配置数量的成本
B_install_cost = 1;      % 万美元/站
H_install_cost = 2;      % 万美元/站
Ees_cost = 105; % 电池配置价格 单位:万美元/10MWh 
EH_cost   = 85; % 氢电池配置价格 原本为45
% 初始投资成本
C_inv = Ees_cost*sum(vals)+EH_cost*sum(vals_H)+B_install_cost*size(idx,2)+H_install_cost*size(idx_H,2); 
% idx vals 为电池储能的配置（分别是位置与容量）
% idx_H vals_H 为氢电池储能的配置（分别是位置与容量）
% 重置成本
C_rep = Ees_cost*sum(vals)/(1+gamma)^10+EH_cost*sum(vals_H)/(1+gamma)^10;
% 资本回收系数
CRF = (gamma*(1+gamma)^alpha)/((1+gamma)^alpha-1);
X = CRF*(C_inv+C_rep)/18; % 365*0.05
% f_outer = X + w_kr*f_inner; 
% f_outer为外层目标函数，f_inner为内层某个典型故障场景集下的目标值，w_kr为上一章节中提到的权重占比

% 不同N-K情况概率占比 40.70% 33.20% 17.47% 6.67% 1.97%
% N-1: 11; 23; 6; 3; 20                                                             对应概率: 0.298	0.258	0.224	0.128	0.092
% N-2: 29-2; 24-14; 22-7; 12-17; 18-26                                              对应概率: 0.089	0.126	0.231	0.280	0.274
% N-3: 30-28-25; 23-14-3; 28-5-20; 30-10-19; 19-30-23                               对应概率: 0.227	0.154	0.289	0.200	0.130
% N-4: 21-3-22-9; 27-16-19-3; 25-27-22-26; 5-4-21-2; 8-30-16-9                      对应概率: 0.181	0.318	0.150	0.055	0.296
% N-5: 13-7-17-4-3; 15-29-26-12-21; 20-21-4-8-23; 24-26-28-27-18; 13-23-19-14-26    对应概率: 0.267	0.200	0.338	0.088	0.107
p1 = [0.298	0.258 0.224	0.128 0.092];
p2 = [0.089	0.126 0.231	0.280 0.274];
p3 = [0.227	0.154 0.289 0.200 0.130];
p4 = [0.181 0.318 0.150 0.055 0.296];
p5 = [0.267 0.200 0.338 0.088 0.107];

ob1 = p1*f1;
ob2 = p2*f2;
ob3 = p3*f3;
ob4 = p4*f4;  
ob5 = p5*f5;
objective(i,:) = 0.407*ob1 + 0.332*ob2 + 0.1747*ob3 + 0.0667*ob4 + 0.0197*ob5 + X;

r1 = p1*r_load1;
r2 = p2*r_load2;
r3 = p3*r_load3;
r4 = p4*r_load4;
r5 = p5*r_load5;
r_load = 0.407*r1 + 0.332*r2 + 0.1747*r3 + 0.0667*r4 + 0.0197*r5;

V1 = p1*V_bias1';
V2 = p2*V_bias2';
V3 = p3*V_bias3';
V4 = p4*V_bias4';
V5 = p5*V_bias5';
V_bias = 0.407*V1 + 0.332*V2 + 0.1747*V3 + 0.0667*V4 + 0.0197*V5;
V_bias = V_bias';

R1 = p1*R_load1';
R2 = p2*R_load2';
R3 = p3*R_load3';
R4 = p4*R_load4';
R5 = p5*R_load5';
R_load = 0.407*R1 + 0.332*R2 + 0.1747*R3 + 0.0667*R4 + 0.0197*R5;

P1 = p1*Rps1;
P2 = p2*Rps2;
P3 = p3*Rps3;
P4 = p4*Rps4;
P5 = p5*Rps5;
Rps = 0.407*P1 + 0.332*P2 + 0.1747*P3 + 0.0667*P4 + 0.0197*P5;
end




