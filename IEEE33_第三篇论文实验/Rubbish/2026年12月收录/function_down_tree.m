% clear 
% clc
% warning off
% 在IEEE33plus IEEE123plus中存在的问题
% a.供电可靠性的计算公式 
% b.IEEE123中内层函数输出功率单位以及计算成本单位的问题（指在IEEE123plus程序中）
% c.IEEE33 IEEE123配电网中一开始无功功率的计算式有问题
% d.探讨储能在一般情况下是否考虑其无功输出
%% 按照文章统一参数
%% 将时间T从1:4变为1
function[objective,r_load,V_bias,R_load,Rps] = function_down_tree(es_nodes,Ees_max,Result)

% 筛选的5个节点重要性最高的点
% candidate_nodes = [24 23 6 8 30];
N_candidate = length(es_nodes);

% 2026.9.24 迭代算法优化结果
H2_nodes = [6]; 
H2_max = [0.6940];

% 现将氢储能作为固定值加入
% H2_nodes = [9]; % 节点9在节点重要性排名中排第6;选择两个氢储能节点以避免由于故障断路而导致大部分节点无法供电
% H2_max = [1]; % 0.5*4=2
% 按照ChatGPT建议以及运行时间推算,将氢储能最大容量设置为储能最大容量的四倍
% αH = 0.5 缓启动的储能倍数
N_H = length(H2_nodes);


%% 1.设参
mpc = case33bw2;
pload = mpc.pload;% 负荷数据
pload_prim = mpc.pload_prim/(1000*10);% 10为基准值 最后得到的负荷为标幺值
qload_prim = mpc.qload_prim/(1000*10);
a = 3.715; % 单时段所有节点有功容量,MW
b = 2.3; % 单时段所有节点无功容量,MW
% pload = pload/a;% 得到各个时段与单时段容量的比例系数
% qload = pload/b;% 假设有功负荷曲线与无功负荷曲线相同
% pload = pload_prim*pload;% 得到33*24的负荷值,每一个时间段每个节点的负荷
% qload = qload_prim*qload;
lambda_load = mpc.pload / 3.715;
pload = pload_prim*lambda_load; % 得到各个时段与单时段容量的比例系数
qload = qload_prim*lambda_load; % 假设有功负荷曲线与无功负荷比例相同;有功和无功采用相同的时间缩放系数

% 选取9-12时作为故障隔离时间
pload = pload(:,9:12);
qload = qload(:,9:12);
branch = mpc.branch;         
r=branch(:,3);         
x=branch(:,4);            
T = 4; %时段数为24小时-改为4小时
nb = 33;%节点数
nl = 37;%支路数
% nc = 5; %联络开关数
upstream=zeros(33,37);%代表流入节点支路
dnstream=zeros(33,37);%代表流出节点支路

for i=1:37
    upstream(branch(i,2),i)=1;
end

for i=1:37
    dnstream(branch(i,1),i)=1;
end

Umax=[1*1*ones(1,T);1.06*1.06*ones(32,T)];
Umin=[1*1*ones(1,T);0.94*0.94*ones(32,T)];

%% 重新定义物理出力限值(Gemini新加入)
% 初始化所有节点出力上限为 0
Pgmax = zeros(nb, T); 
Qgmax = zeros(nb, T);

% (1) 主网节点 (节点 1)
Pgmax(1, :) = 0.09; % 对应 10MW
Qgmax(1, :) = 0.09;

% (2) 定义分布式电源 (DER) 的物理容量
Pgmax(es_nodes, :) = 0.1; 
Qgmax(es_nodes, :) = 0.1;

Pgmax(H2_nodes, :) = 0.2; 
Qgmax(H2_nodes, :) = 0.2;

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
            
% 定义节点状态变量-用以判断节点是否正常运行
u = binvar(nb,T);
lamda=sdpvar(33,T,'full');% 负荷损失的状态变量
Zij=binvar(nl,T);%网架结构  
% 定义Zij_d Zji_r 虚拟数的父子方向
Zij_d=binvar(nl,T);
Zji_r=binvar(nl,T);
% Z0=[ones(nl-nc,1);zeros(nc,1)];%初始拓扑                      
% assign(Zij,Z0); 
% Zd0(i,t) = 1:
% virtual root 0 --> physical bus i 大的虚拟根节点连接到所有的分布式电源节点中
Zd0 = binvar(nb,T,'full');
% Zr0(i,t) = 1:
% physical bus i --> virtual root 0
Zr0 = binvar(nb,T,'full');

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
% 氢储能功率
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
Constraints = [Constraints, U(1, :) == 1.0]; % 首节点电压为1
Constraints = [Constraints, 0.94^2*u<= U,U <= 1.06^2*u]; % 电压波动范围约束

% Constraints = [Constraints, Zr0 == 0]; % Eq. (24)
%% 商品流约束-问题：出现了环流情况
% 论文观点为,除开故障状况,否则32条主干支路无法随便关断
pg_st = [1 es_nodes H2_nodes];
% Fij=sdpvar(37,T,'full'); 
% Wj=sdpvar(7,T,'full'); 
M_2=50;
for t=1:T
    % Constraints = [Constraints, sum(Zd0(:,t)) >= 1]; % Eq. (23) % 大的虚拟根节点至少连接到一个电源节点
    
    % Eq. (19)
    % du = u(branch(:,1),t) - u(branch(:,2),t);
    % Constraints = [Constraints, Zij(:,t) - 1 <= du];
    % Constraints = [Constraints, du <= 1 - Zij(:,t)];

    for k=1:33
        node_out=branch(:,1)==k;
        node_in=branch(:,2)==k;
        incoming = Zd0(i,t);
        if ~isempty(node_in)
            incoming = incoming + sum(Zij_d(node_in,t));
        end
        if ~isempty(node_out)
            incoming = incoming + sum(Zji_r(node_out,t));
        end
        % Each bus has at most one parent
        % Constraints = [Constraints, incoming <= 1]; % Eq. (16)
        % If x_i = 1, it must have a parent
        % Constraints = [Constraints, incoming >= u(k,t)]; % Eq. (17)


        if ~ismember(k,pg_st)
            % Constraints=[Constraints,sum(Fij(node_out,t))-sum(Fij(node_in,t))==-u(k,t)]; 
            % Constraints = [Constraints, u(k,t) >= Iij(node_out, t)]; % 非源节点只能等待电流注入
            % Constraints = [Constraints, u(k,t) >= Iij(node_in, t)];
            Constraints = [Constraints, u(k,t) <= 1]; % Eq. (15)
            Constraints = [Constraints, Zd0(k,t) == 0];% Eq. (26)

        else
            % Constraints=[Constraints,sum(Fij(node_out,t))-sum(Fij(node_in,t))==Wj(pg_st==k,t)-u(k,t)];
            Constraints = [Constraints, u(pg_st,t) == 1];  % Eq. (14)
            Constraints = [Constraints, Zd0(pg_st,t) == 1]; % Eq. (25)
        end     
    end
Constraints=[Constraints,Zij(Result,t) == 0]; % 此时,任何可关断开关闭合都会导致环路
end
% Constraints=[Constraints,sum(Zij,1) <= sum(u,1)-1]; % 新增防止环流的点边约束
Constraints=[Constraints,sum(Zij,1) <= 32];
Constraints=[Constraints,sum(Zij(1:32,:),1) >= 32-size(Result,2)];
% Constraints=[Constraints,-M_2.*Zij<=Fij,Fij<=M_2.*Zij];
% Constraints=[Constraints,-M_2.*(2-Zij)<=Fij,Fij<=M_2.*(2-Zij)];

% Constraints=[Constraints,Wj>=1];
% for i = 1:size(pg_st, 2)
    % node_idx = pg_st(i);
    % 只要该 DER 节点在线，其供应量 Wj 就必须至少为 1（供应自己）
    % Constraints = [Constraints, Wj(i, :) >= u(node_idx, :)];
% end
% Constraints = [Constraints, 0 <= Wj,Wj <= M_2 .* u(pg_st, :)];
% for t = 1:T
    % Constraints = [Constraints, sum(Wj(:,t)) == sum(u(:,t))];
% end

%二阶锥约束  
for i = 1:37
    for t = 1:T
        Constraints = [Constraints;
            cone([2*Pij(i,t); 2*Qij(i,t);Iij(i,t) - U(branch(i,1),t)], Iij(i,t) + U(branch(i,1),t))]; 
    end
end

%% 通用约束
%发电机功率约束           
Constraints = [Constraints, 0 <= Pg,Pg <= u .* Pgmax,-Qgmax.*u <= Qg,Qg <= u .* Qgmax];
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
Constraints = [Constraints,0<=lamda,lamda <= u];

%% 新增约束
Constraints = [Constraints,Zij==Zij_d+Zji_r;]; % Eq. (18)


% 定义各种成本(单位:美元/千瓦时=万美元/10MWh)
pload_cost = 3.5; % 负荷损失成本
% ploss_cost = 0.08; ob2 = ploss_cost * sum(sum(Iij.*(r*ones(1,T)))); 
Pes_dc_cost = 0.2; % 储能放电成本 
Pfc_cost = 0.6; % 氢储能/燃料电池放电成本

%% 4.设目标函数-内层的目标函数(单位:万美元)
% objective = sum(sum(Iij.*(r*ones(1,T)))) + sum(sum(pload))+sum(sum(-lamda.*pload))+;%网损最小+负荷损失最小;可以在sum(sum(-lamda.*pload))前乘以负荷重要性矩阵
ob1 = pload_cost * sum(sum((pload-lamda.*pload)));
ob2 = Pfc_cost * sum(sum(Pfc));
ob3 = Pes_dc_cost*sum(sum(Pes_dc));
objective = ob1+ob2+ob3;

r_load = sum(sum(lamda.*pload))/sum(sum(pload)); % 负荷恢复率
% V_bias = sum(abs(sqrt(U)-1))/33; % 电压偏差情况（分为四个周期）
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
t_sum = nnz(value(lamda) <= 1e-4)-1*4; % nnz:计算为零元素的数量;t_sum:表示所有情况下的累积用户中断持续时间
Rps  = 1-t_sum/((nb-1)*T); % 1-所有用户中断持续时间/(用户数*时间)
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