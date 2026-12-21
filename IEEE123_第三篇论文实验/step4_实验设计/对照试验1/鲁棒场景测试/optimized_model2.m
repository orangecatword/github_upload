% clear 
% clc
% warning off
%% 按照文章统一参数
%% IEEE123的输出功率单位与IEEE33不同,初始数值设置要大10倍
function[objective,r_load,V_bias,R_load,Rps] = optimized_model2(breakage)

Result = find(breakage);
es_nodes = [8,18,36,42,50,67,73,108];
Ees_max = [2.9998,2.8935,2.0216,2.9283,3.2449,2.1308,2.0046,2.0432];
N_candidate = length(es_nodes);

% 优化后的氢储能配置结果
H2_nodes = [13,25,65,89];
H2_max = [4.1644,4.0339,4.2800,5.4333];
N_H = length(H2_nodes);

%% 开始更改鲁棒结果
% objective 0.1706 r_load 0.9725 Rps 0.9665  p = 0.02 num = 200
% objective 0.1694 r_load 0.9722 Rps 0.9666  p = 0.02 num = 500
% objective 0.1726 r_load 0.9711 Rps 0.9658  p = 0.02 num = 1000

% objective 0.3119 r_load 0.9239 Rps 0.9115  p = 0.05 num = 200
% objective 0.3123 r_load 0.9271 Rps 0.9181  p = 0.05 num = 500
% objective 0.3058 r_load 0.9296 Rps 0.9197  p = 0.05 num = 1000

% objective 0.5429 r_load 0.8512 Rps 0.8365  p = 0.1 num = 200
% objective 0.5429 r_load 0.8491 Rps 0.8330  p = 0.1 num = 500
% objective 0.5378 r_load 0.8508 Rps 0.8381  p = 0.1 num = 1000
0
%% 1.设参
mpc = IEEE123_data;
pload = mpc.pload;% 负荷数据
pload_prim = mpc.bus(:,3);% grid_IEEE123_1 基准单位为1MVA
qload_prim = mpc.bus(:,4);
a = 3.49; % 单时段所有节点有功容量,MW  3.49MW+1.92jkVA
b = 1.92; % 单时段所有节点无功容量,MW
% pload = pload/a;% 得到各个时段与单时段容量的比例系数
% qload = pload/b;% 假设有功负荷曲线与无功负荷曲线相同
% pload = pload_prim*pload;% 得到33*24的负荷值,每一个时间段每个节点的负荷
% qload = qload_prim*qload;
lambda_load = mpc.pload / 3.49;
pload = pload_prim*lambda_load; % 得到各个时段与单时段容量的比例系数
qload = qload_prim*lambda_load; % 假设有功负荷曲线与无功负荷比例相同;有功和无功采用相同的时间缩放系数
% 选取9-12时作为故障隔离时间
pload = pload(:,9:12);
qload = qload(:,9:12);
branch = mpc.branch;         
r=branch(:,3);         
x=branch(:,4);            
T = 4; %时段数为24小时-改为4小时
nb = 123;%节点数
nl = 124;%支路数
% nc = 5; %联络开关数
upstream=zeros(123,124);%代表流入节点支路
dnstream=zeros(123,124);%代表流出节点支路

for i=1:124
    upstream(branch(i,2),i)=1;
end

for i=1:124
    dnstream(branch(i,1),i)=1;
end

Umax=[1*1*ones(1,T);1.06*1.06*ones(122,T)];
Umin=[1*1*ones(1,T);0.94*0.94*ones(122,T)];

%% 重新定义物理出力限值(Gemini新加入)
% 初始化所有节点出力上限为 0
Pgmax = zeros(nb, T); 
Qgmax = zeros(nb, T);

% (1) 主网节点 (节点 1)
Pgmax(114, :) = 0.9;
Qgmax(114, :) = 0.9;

% (2) 定义分布式电源 (DER) 的物理容量
Pgmax(es_nodes, :) = 1; 
Qgmax(es_nodes, :) = 1;

Pgmax(H2_nodes, :) = 2; 
Qgmax(H2_nodes, :) = 2;

%% 2.设变量
for i = 1:1
  yalmip('clear')
U = sdpvar(nb,T);%电压的平方
Iij = sdpvar(nl,T);%电流的平方
Pij = sdpvar(nl,T);%线路有功
Qij = sdpvar(nl,T);%线路无功
Pg = sdpvar(nb,T);%发电机有功
Qg = sdpvar(nb,T);%发电机无功
P = sdpvar(nb,T);
Q = sdpvar(nb,T);

lamda=sdpvar(123,T,'full');% 负荷损失的状态变量
Zij=binvar(nl,T);%网架结构               

%% 电池储能变量
% 储能状态
Ies_c = binvar(N_candidate, T,'full');% 充电状态
Ies_dc = binvar(N_candidate, T,'full');% 放电状态
% 储能容量-根据论文修改
Ees_max = Ees_max';
% 储能设备剩余能量
Ees = sdpvar(N_candidate, T+1,'full'); 
% 储能功率
Pes_c = sdpvar(N_candidate, T,'full');% 充电功率
Pes_dc = sdpvar(N_candidate, T,'full');% 放电功率

%% 氢储能变量
% N_H：现场氢站数量；T：调度时域长度；delta_t：单个时段长度(h)
u_el = binvar(N_H, T, 'full');      % 电解槽运行状态
u_fc = binvar(N_H, T, 'full');      % 燃料电池运行状态

H2_max = H2_max';
EH  = sdpvar(N_H, T+1, 'full');     % 储氢量 E^H (MWh_H2)

Pel = sdpvar(N_H, T, 'full');       % 电解槽耗电制取氢气功率 P^E (MW)
Pfc = sdpvar(N_H, T, 'full');       % 氢气通过燃料电池发电功率 P^F (MW)

EHS = sdpvar(N_H, T, 'full');   % 售出的氢能量，单位应与 EH 一致


%% 3.设约束
Constraints = [];    
%% 储能约束-可以取消充放电的功率和最好一致的约束，以增强储能供电能力
Constraints = [Constraints;
    Ies_c == 0;
    Ies_dc == 1; % 储能状态约束
    Pes_c == 0;
    Pes_dc >= 0;
    Pes_dc <= 0.1*Ies_dc.*(Ees_max*ones(1,T));
    
    Ees(:,1) == 0.5*Ees_max;
    Ees >= 0.2 * Ees_max*ones(1,T+1);
    Ees <= 0.8 * Ees_max*ones(1,T+1)
    ];
Constraints = [Constraints;
    Ees(:, 2:T+1) == Ees(:, 1:T) + 0.9*Pes_c - 1.1*Pes_dc];

%% 氢储能约束-增加了在存储过程中的损耗率以及氢出售的利润
Constraints = [Constraints;
    u_fc == 1;
    u_el == 0; % 储能状态约束
    Pfc >= 0;
    Pel == 0;
    Pfc <= 0.1*u_fc.*(H2_max*ones(1,T));
    Pfc(:,1) <= 0.1*0.5*H2_max; % HESS的慢启动性质
    EH(:,1) == 0.5*H2_max;
    EH >= 0.2 * H2_max*ones(1,T+1);
    EH <= 0.8 * H2_max*ones(1,T+1)
    ];
Constraints = [Constraints;
    EH(:, 2:T+1) == EH(:, 1:T) + 0.9*Pel - 1.1*Pfc];


%% 潮流约束
% 节点功率约束
Constraints = [Constraints, pload.*lamda - Pg == upstream*Pij - upstream*(Iij.*(r*ones(1,T))) - dnstream*Pij];
Constraints = [Constraints, qload.*lamda - Qg == upstream*Qij - upstream*(Iij.*(x*ones(1,T))) - dnstream*Qij];%节点注入无功

m = 1.06*1.06 - 0.94*0.94;
M = (ones(nl,T) - Zij)*m;             
Constraints = [Constraints, U(branch(:,1),:) - U(branch(:,2),:) <=  M + 2*(r*ones(1,T)).*Pij + 2*(x*ones(1,T)).*Qij - ((r.^2 + x.^2))*ones(1,T).*Iij];
Constraints = [Constraints, U(branch(:,1),:) - U(branch(:,2),:) >= -M + 2*(r*ones(1,T)).*Pij + 2*(x*ones(1,T)).*Qij - ((r.^2 + x.^2))*ones(1,T).*Iij];

%节点电压约束               
Constraints = [Constraints, U(114, :) == 1.0]; % 首节点电压为1
Constraints = [Constraints, 0.94^2<= U,U <= 1.06^2]; % 电压波动范围约束

%% 商品流约束-问题：出现了环流情况
% 论文观点为,除开故障状况,否则32条主干支路无法随便关断
% pg_st = [1 7 12 27 es_nodes];
% Fij=sdpvar(124,T,'full'); 
% Wj=sdpvar(7,T,'full'); 
% M_2=100;
for t=1:T
    % for k=1:123
    %     if ~ismember(k,pg_st)
    %         node_out=find(branch(:,1)==k);
    %         node_in=find(branch(:,2)==k);
    %         Constraints=[Constraints,sum(Fij(node_out,t))-sum(Fij(node_in,t))==-1];
    %     else
    %         node_out=find(branch(:,1)==k);
    %         node_in=find(branch(:,2)==k);
    %         Constraints=[Constraints,sum(Fij(node_out,t))-sum(Fij(node_in,t))==Wj(find(pg_st==k),t)]; % 更接近于原本的参考程序
    %     end
    % end
    Constraints=[Constraints,Zij(Result,t) == 0];
end
% Constraints=[Constraints,-M_2.*Zij<=Fij<=M_2.*Zij];
% Constraints=[Constraints,-M_2.*(2-Zij)<=Fij<=M_2.*(2-Zij)];
% Constraints=[Constraints,Wj>=1];

Constraints=[Constraints,sum(Zij,1) <= 122];
Constraints=[Constraints,sum(Zij(1:122,:),1) >= 122-size(Result,2)];


%二阶锥约束  
for i = 1:124
    for t = 1:T
        Constraints = [Constraints;
            cone([2*Pij(i,t); 2*Qij(i,t);Iij(i,t) - U(branch(i,1),t)], Iij(i,t) + U(branch(i,1),t))]; 
    end
end

%% 通用约束
%发电机功率约束           
Constraints = [Constraints, 0 <= Pg,Pg <= Pgmax,-Qgmax <= Qg,Qg <= Qgmax];
Constraints = [Constraints, Pg(es_nodes, :) == Pes_dc];
Constraints = [Constraints, Pg(H2_nodes, :) == Pfc];

%%
%支路电流约束-加上这个约束运算速度过慢
Constraints = [Constraints, 0 <= Iij,Iij <= 1.1*Zij];
%支路功率约束
Constraints = [Constraints, -1.1*Zij <= Pij,Pij <= 1.1*Zij];
% 不能给支路无功功率施加约束
Constraints = [Constraints, -1.1*Zij <= Qij,Qij <= 1.1*Zij];
% 负荷损失的状态变量
Constraints = [Constraints,0<=lamda,lamda <= 1];

% 定义各种成本(单位:美元/千瓦时=万美元/10MWh)
pload_cost = 3.5; % 负荷损失成本
% ploss_cost = 0.08; ob2 = ploss_cost * sum(sum(Iij.*(r*ones(1,T)))); 
Pes_dc_cost = 0.2; % 储能放电成本 
Pfc_cost = 0.6; % 氢储能/燃料电池放电成本

%% 4.设目标函数-内层的目标函数(单位:万美元)
% objective = sum(sum(Iij.*(r*ones(1,T)))) + sum(sum(pload))+sum(sum(-lamda.*pload))+;%网损最小+负荷损失最小;可以在sum(sum(-lamda.*pload))前乘以负荷重要性矩阵
ob1 = pload_cost * sum(sum((pload-lamda.*pload))) * 0.1; % 乘0.1表示单位换算
ob2 = Pfc_cost * sum(sum(Pfc)) * 0.1;
ob3 = Pes_dc_cost*sum(sum(Pes_dc)) * 0.1;
objective = ob1+ob2+ob3;

r_load = sum(sum(lamda.*pload))/sum(sum(pload)); % 负荷恢复率
% V_bias = sum(abs(sqrt(U)-1))/123; % 电压偏差情况（分为四个周期）
V_bias = sum(abs(sqrt(U)-1),2)/4; % 电压偏差情况(分33个节点考虑)
% R_load = sum((lamda.*pload)./pload,2)/4;
% 按总量除总量的解法
R_load = sum(lamda.*pload,2)./sum(pload,2);

%% 5.设求解器
ops = sdpsettings('solver', 'cplex', 'verbose', 0);
ops.cplex.preprocessing.presolve = 1; % 启用预处理
ops.cplex.workmem = 4096; 
ops.cplex.mip.strategy.search = 1;  % 使用动态搜索
ops.cplex.mip.tolerances.mipgap = 0.0001;  % 放宽最优间隙
ops.cplex.mip.tolerances.absmipgap = 1e-3; % 绝对间隙
ops.cplex.mip.strategy.heuristicfreq = 50; % 调整启发式频率
ops.cplex.threads = 1;        % ⭐ 关键 限制每个 CPLEX 求解器仅用 1 线程
ops.cplex.parallel = 0;       % ⭐ 关键 禁用 CPLEX 内部并行
ops.cplex.nodefileind = 2;    % 启用节点压缩磁盘文件
sol=optimize(Constraints,objective,ops);
end
% 目标函数值
ob1 = value(ob1);ob2 = value(ob2);ob3 = value(ob3);
objective = value(objective);
r_load = value(r_load);
V_bias = value(V_bias);
R_load = value(R_load);

% 供电可靠性
t_sum = 0;
t_sum = nnz(value(lamda) <= 1e-4)-38*4; % nnz:计算非零元素的数量;t_sum:表示所有情况下的累积用户中断持续时间
Rps  = 1-t_sum/((nb-38)*T); % 1-所有用户中断持续时间/(用户数*时间)
%% 6.输出AMPL模型
%saveampl(Constraints,objective,'mymodel');
%% 7.分析错误标志
if sol.problem == 0
    disp('succcessful solved');
else
    disp('error');
    yalmiperror(sol.problem)
end
%% 8.得到运行结果
U = value(U);Iij = value(Iij);Pij = value(Pij);Qij = value(Qij);Pg = value(Pg);
Zij = value(Zij);lamda = value(lamda);
% Fij = value(Fij);Wj = value(Wj);
Pes_c = value(Pes_c);Pes_dc = value(Pes_dc);Ees = value(Ees);
Pfc = value(Pfc);
end