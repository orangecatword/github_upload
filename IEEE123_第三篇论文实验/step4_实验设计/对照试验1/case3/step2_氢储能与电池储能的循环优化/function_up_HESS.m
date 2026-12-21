function[objective] = function_up_HESS(x,idx,vals) 

%% 功能：将1×33向量分解为3个独热向量 + 非零值列表 下层
%% 1.设参
N = 20; % 样本数
objective = zeros(N,1);
f1 = zeros(4,1); % 定义子函数的目标函数
f3 = zeros(4,1);

r_load1 = zeros(4,1); % 定义各个场景的故障恢复率
r_load3 = zeros(4,1);

R_load1 = zeros(123,4); % 定义各个场景的节点故障恢复率
R_load3 = zeros(123,4);

V_bias1 = zeros(123,4); % 定义各个场景节点的电压偏差
V_bias3 = zeros(123,4);

Rps1 = zeros(4,1); % 定义各个场景的供电可靠性
Rps3 = zeros(4,1);
                          
% 建立20个样本
for i = 1:N

% x = [0	0	0	0	0	0.122372814151381	0	0.442246481586313	0	0	0	0	0	0	0	0	0	0	0	0	0	0	0.298942584145761	0.331494033628370	0	0	0	0	0	0.587744562955325	0	0	0];
% ===== 1️⃣ 找出非零元素位置与数值 =====
idx_H = find(x(i,:) ~= 0);      % 非零元素索引
vals_H = x(i,idx_H);              % 非零元素取值

N_6 = [42 103 23 25 63 10; 42 52 96 17 72 109; 31 121 113 66 108 75; 83 81 15 49 33 84];
N_7 = [72 10 24 93 42 99 16; 55 62 73 106 15 34 8; 109 57 71 2 86 49 14; 45 107 90 50 108 12 22];

tic
for j = 1:4
    [f1(j),r_load1(j),V_bias1(:,j),R_load1(:,j),Rps1(j)] = function_down_AOA(idx,vals,idx_H,vals_H,N_6(j,:));
    [f3(j),r_load3(j),V_bias3(:,j),R_load3(:,j),Rps3(j)] = function_down_AOA(idx,vals,idx_H,vals_H,N_7(j,:));
end
toc

gamma = 0.08;   % 年现率
alpha = 20;     % 项目寿命，建议 20 年; 电池每10年更换1次
B_install_cost = 1;      % 万美元/站
H_install_cost = 2;      % 万美元/站
Ees_cost = 105; % 电池配置价格 单位:万美元/10MWh 
EH_cost   = 85; % 氢电池配置价格
% 初始投资成本
% C_inv = Ees_cost*sum(vals)+EH_cost*0.3;
C_inv = (Ees_cost*sum(vals)+EH_cost*sum(vals_H))*0.1+B_install_cost*size(idx,2)+H_install_cost*size(idx_H,2); % 当前氢储能的容量为1
% 重置成本
C_rep = (Ees_cost*sum(vals)/(1+gamma)^10+EH_cost*sum(vals_H)/(1+gamma)^10)*0.1;
% 资本回收系数
CRF = (gamma*(1+gamma)^alpha)/((1+gamma)^alpha-1);
% X = CRF*(C_inv+C_rep)/365; 
X = CRF*(C_inv+C_rep)/18; % 365*0.05

% 不同N-K情况概率占比
% N-6: 取4 42 103 23 25 63 10; 42 52 96 17 72 109; 31 121 113 66 108 75; 83 81 15 49 33 84         对应概率: 0.257 0.167 0.284 0.292
% N-7: 取4 72 10 24 93 42 99 16; 55 62 73 106 15 34 8; 109 57 71 2 86 49 14; 45 107 90 50 108 12 22对应概率: 0.343 0.232 0.137 0.288

p1 = [0.257 0.167 0.284 0.292];
p3 = [0.343 0.232 0.137 0.288];

ob1 = p1*f1;
ob3 = p3*f3;
objective(i,:) = 0.5*ob1 + 0.5*ob3 + X;

r1 = p1*r_load1;
r3 = p3*r_load3;
r_load = 0.5*r1 + 0.5*r3;

V1 = p1*V_bias1';
V3 = p3*V_bias3';
V_bias = 0.5*V1 + 0.5*V3;

R1 = p1*R_load1';
R3 = p3*R_load3';
R_load = 0.5*R1 + 0.5*R3;

% 以往计算用户平均停电时间都是直接数数，现在不能继续采用此方法
% 计算供电可靠性Rps
P1 = p1*Rps1;
P3 = p3*Rps3;
Rps = 0.5*P1 + 0.5*P3;

end




