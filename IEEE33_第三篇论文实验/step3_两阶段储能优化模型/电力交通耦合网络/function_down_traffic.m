% clear 
% clc
% warning off
% 加入MESS后 在故障恢复率 电压偏差 供电可靠性 目标函数这些指标均有明显提升(前提时不考虑MESS相关成本)
%% 按照文章统一参数
%% 将时间T从1:4变为1
function[objective,r_load,V_bias,R_load,Rps] = function_down_traffic(es_nodes,Ees_max,Result)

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

% 建立MESS在Sioux Falls交通网络中的移动约束
%
% 输入：
% traffic        Sioux Falls交通网络结构体
% T_TN           总时间步数
% Delta_t        每个时间步对应的实际时间
% Nmess          MESS数量
% init_node      每台MESS初始交通节点
% road_available 道路可用状态，大小为Nlink×T;假设道路不发生故障
% t0_scale       自由流时间缩放系数
%
% 输出：
% Constraints    YALMIP约束集合
% y_mess{m}(i,t) 第m台MESS在时刻t是否位于节点i
% x_mess{m}(l,t) 第m台MESS在时刻t是否进入道路l
% travel_step(l) 第l条道路所需的离散时间步数

%% 1.设参
%% 1.1配电网络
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

%% 1.2交通网络
traffic = caseSiouxFalls; % Sioux Falls交通网络结构体
branch_t = traffic.branch;
Nnode = traffic.n_node;
Nlink = traffic.n_link;

from = branch_t(:,traffic.col.from);
to = branch_t(:,traffic.col.to);
t0 = branch_t(:,traffic.col.t0);

init_node = [1 11]; % 一台MESS的初始位置
T_TN = 16; % 总时间步数,和配电网端对接 16 = 4*4,以15min为每个时间步对应的实际时间
Delta_t_TN = 15; % 每个时间步对应的实际时间
t0_scale = 5; % 自由流时间缩放系数,5为chatgpt建议取值
Nmess = length(init_node); % MESS数量
road_available = ones(Nlink,T_TN); % 道路可用状态,大小为NlinkxT;当前假设道路不发生故障
travel_time = t0_scale .* t0; % 道路实际行驶时间
travel_step = ceil(travel_time ./ Delta_t_TN); % 转换为离散时间步
travel_step = max(travel_step,ones(Nlink,1));

% 耦合网络-避免和固定储能节点合并
Coupling = [
     3    25
    10    7
    14    31
    24    9
];
Nport = size(Coupling,1);

% 建立TN-PN连接矩阵H
% H(i,n)=1：TN节点i与PN节点n存在MESS接入接口
% H = zeros(nb,Nnode);
% for c = 1:Nport
%     tn = Coupling(c,1);
%     pn = Coupling(c,2);
%     H(tn,pn) = 1;
% end
Pmess_max = 0.2; % 移动MESS最大输出功率
Qmess_max = 0.2;
%% 2.设变量
%% 2.1配电网络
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

lamda=sdpvar(33,T,'full');% 负荷损失的状态变量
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
% 氢储能功率
Pel = sdpvar(N_H, T, 'full');       % 电解槽耗电制取氢气功率 P^E (MW)
Pfc = sdpvar(N_H, T, 'full');       % 氢气通过燃料电池发电功率 P^F (MW)

EHS = sdpvar(N_H, T, 'full');   % 售出的氢能量，单位应与 EH 一致

%% 2.2交通网络
y_mess = cell(Nmess,1);
x_mess = cell(Nmess,1);
% y_mess{m}(i,t) 第m台MESS在时刻t是否位于节点i
% x_mess{m}(l,t) 第m台MESS在时刻t是否进入道路l
for m = 1:Nmess
    y_mess{m} = binvar(Nnode,T_TN+1,'full');
    x_mess{m} = binvar(Nlink,T_TN,'full');
end
% y_mess = binvar(Nnode,T_TN+1,'full'); % 从0时刻到16时刻历经17个位置
% x_mess = binvar(Nlink,T_TN,'full');

% 定义每辆MESS独立的PN注入变量
Pmess_each = cell(Nmess,1);
Qmess_each = cell(Nmess,1);
for m = 1:Nmess
    Pmess_each{m} = sdpvar(nb,T,'full');
    Qmess_each{m} = sdpvar(nb,T,'full');
end
% 不同MESS的功率和
Pmess_PN = sdpvar(nb,T,'full');
Qmess_PN = sdpvar(nb,T,'full');

% 定义MESS在IEEE33中的有功注入变量
% Pmess_PN = sdpvar(nb,T,'full');
% Qmess_PN = sdpvar(nb,T,'full');

%% 3.设约束
Constraints = []; 
%% 3.1配电网络    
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
% 2026.9.28 新增移动储能功率
Constraints = [Constraints, pload.*lamda - Pg - Pmess_PN == upstream*Pij - upstream*(Iij.*(r*ones(1,T))) - dnstream*Pij];
Constraints = [Constraints, qload.*lamda - Qg - Qmess_PN == upstream*Qij - upstream*(Iij.*(x*ones(1,T))) - dnstream*Qij];%节点注入无功

m = 1.06*1.06 - 0.94*0.94;
M = (ones(nl,T) - Zij)*m;             
Constraints = [Constraints, U(branch(:,1),:) - U(branch(:,2),:) <=  M + 2*(r*ones(1,T)).*Pij + 2*(x*ones(1,T)).*Qij - ((r.^2 + x.^2))*ones(1,T).*Iij];
Constraints = [Constraints, U(branch(:,1),:) - U(branch(:,2),:) >= -M + 2*(r*ones(1,T)).*Pij + 2*(x*ones(1,T)).*Qij - ((r.^2 + x.^2))*ones(1,T).*Iij];

%节点电压约束               
Constraints = [Constraints, U(1, :) == 1.0]; % 首节点电压为1
Constraints = [Constraints, 0.94^2<= U,U <= 1.06^2]; % 电压波动范围约束

%% 商品流约束-问题：出现了环流情况
% 论文观点为,除开故障状况,否则32条主干支路无法随便关断
% pg_st = [1 7 12 27 es_nodes];
% Fij=sdpvar(37,T,'full'); 
% Wj=sdpvar(7,T,'full'); 
% M_2=100;
for t=1:T
    % for k=1:33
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

Constraints=[Constraints,sum(Zij,1) <= 32];
Constraints=[Constraints,sum(Zij(1:32,:),1) >= 32-size(Result,2)];


%二阶锥约束  
for i = 1:37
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

%% 3.2交通网络
%% 3.2.1 MESS初始位置约束
for m = 1:Nmess
    y0 = zeros(Nnode,1);
    y0(init_node(m)) = 1;
    Constraints = [Constraints, y_mess{m}(:,1) == y0];
end
    % y0 = zeros(Nnode,1);
    % y0(init_node) = 1;
    % Constraints = [Constraints, y_mess(:,1) == y0];

%% 3.2.2 每台MESS同一时刻最多位于一个节点
% 当MESS位于道路中时，sum(y_mess(:,t))=0
for m = 1:Nmess
    for t = 1:T_TN+1
        Constraints = [Constraints, sum(y_mess{m}(:,t)) <= 1];
    end
end
    % Constraints = [Constraints, sum(y_mess,1) <= 1];
%% 3.2.3 道路故障约束
% road_available(l,t)=0时，禁止进入道路l
for m = 1:Nmess
    Constraints = [Constraints, x_mess{m}(:) <= road_available(:)]; % 应该未考虑道路流量上限
end
    % Constraints = [Constraints, x_mess(:) <= road_available(:)];

%% 3.2.4 只有位于某节点时，MESS才能从该节点出发
% sum_{l∈out(i)} x(m,l,t) <= y(m,i,t)
for m = 1:Nmess
    for t = 1:T_TN
        for i = 1:Nnode
            out_idx = find(from == i);
            if ~isempty(out_idx)
                Constraints = [Constraints, 
                    sum(x_mess{m}(out_idx,t)) <= y_mess{m}(i,t)];
            end
        end
    end
end
% for t = 1:T_TN
%     for i = 1:Nnode
%         out_idx = find(from == i);
%         if ~isempty(out_idx)
%             Constraints = [Constraints, sum(x_mess(out_idx,t)) <= y_mess(i,t)];
%         end
%     end
% end

%% 3.2.5 禁止在仿真时间结束后才到达
% 要求：t + travel_step(l) <= T_TN
for m = 1:Nmess
    for l = 1:Nlink
        latest_depart = T_TN - travel_step(l);
        if latest_depart < T_TN
            first_forbidden = max(1,latest_depart + 1);
            Constraints = [Constraints, x_mess{m}(l,first_forbidden:T_TN) == 0];
        end
    end
end
% for l = 1:Nlink
%     latest_depart = T_TN + 1 - travel_step(l);
%     if latest_depart < T_TN
%         first_forbidden = max(1,latest_depart + 1);
%         Constraints = [Constraints, x_mess(l,first_forbidden:T_TN) == 0];
%     end
% end

%% 3.2.6 MESS节点状态动态约束
% y(i,t+1)
% = y(i,t)
% - 当前从节点i离开的MESS
% + 当前到达节点i的MESS
for m = 1:Nmess
    for t = 1:T_TN
        for i = 1:Nnode
            % 从节点i离开的MESS
            out_idx = find(from == i);
            outflow = 0;
            if ~isempty(out_idx)
                outflow = sum(x_mess{m}(out_idx,t));
            end
            % 在t+1时刻到达节点i的MESS
            in_idx = find(to == i);
            inflow = 0;
            for kk = 1:length(in_idx)
                l = in_idx(kk);
                departure_time = t + 1 - travel_step(l);
                if departure_time >= 1
                    inflow = inflow + x_mess{m}(l,departure_time);
                end
            end
            % 节点状态更新
            Constraints = [Constraints, y_mess{m}(i,t+1) == y_mess{m}(i,t) - outflow + inflow];
        end
    end
end
% for t = 1:T_TN
%     for i = 1:Nnode
%         % 从节点i离开的MESS
%         out_idx = find(from == i);
%         outflow = 0;
%         if ~isempty(out_idx)
%             outflow = sum(x_mess(out_idx,t));
%         end
%         % 在t+1时刻到达节点i的MESS
%         in_idx = find(to == i);
%         inflow = 0;
%         for kk = 1:length(in_idx)
%             l = in_idx(kk);
%             departure_time = t + 1 - travel_step(l);
%             if departure_time >= 1
%                 inflow = inflow + x_mess(l,departure_time);
%             end
%         end
%         % 节点状态更新
%         Constraints = [Constraints, y_mess(i,t+1) == y_mess(i,t) - outflow + inflow];
%     end
% end

% 非TN-PN接口节点禁止MESS注入
PN_port_nodes = unique(Coupling(:,2));
PN_non_port = setdiff(1:nb,PN_port_nodes);

for m = 1:Nmess
    Constraints = [Constraints, Pmess_each{m} >= 0];
    % Constraints = [Constraints, Qmess_each{m} >= 0];
    if ~isempty(PN_non_port)
        Constraints = [Constraints, Pmess_each{m}(PN_non_port,:) == 0];
        Constraints = [Constraints, Qmess_each{m}(PN_non_port,:) == 0];
    end
end
% MESS只允许放电，不允许出现负功率
% Constraints = [Constraints, Pmess_PN >= 0]; 
% if ~isempty(PN_non_port)
%     Constraints = [Constraints, Pmess_PN(PN_non_port,:) == 0];
%     Constraints = [Constraints, Qmess_PN(PN_non_port,:) == 0];
% end

%% 3.2.7 汇总所有MESS在PN侧的功率约束
Constraints = [Constraints, Pmess_PN == Pmess_each{1}+Pmess_each{2}];
Constraints = [Constraints, Qmess_PN == Qmess_each{1}+Qmess_each{2}];


%% 3.2.8 TN-PN位置-功率耦合约束
% 当前设置：
% Delta_t_PN = 60 min
% Delta_t_TN = 15 min
% 所以：
% ratio = 4
% PN时段1：[0,60] min
% 对应TN状态：
% y(:,1:5)
% PN时段2：[60,120] min
% 对应TN状态：
% y(:,5:9)
% PN时段3：[120,180] min
% 对应TN状态：
% y(:,9:13)
%
% PN时段4：[180,240] min
% 对应TN状态：
% y(:,13:17)
%
% 若MESS需要在某PN节点持续输出1 h，
% 则要求它在该小时覆盖的全部TN状态时刻
% 均停留在对应TN接口节点。
ratio = 4;
for k = 1:T
    % 当前PN时间段所覆盖的TN状态
    state_start = (k-1)*ratio + 1;    
    state_end = k*ratio + 1;
    TN_state_idx = state_start:state_end;
    % 对每一个TN-PN接口建立耦合约束
    for m = 1:Nmess
        for c = 1:Nport
            tn = Coupling(c,1);
            pn = Coupling(c,2);
            for s = TN_state_idx
                Constraints = [Constraints, Pmess_each{m}(pn,k) <= Pmess_max * y_mess{m}(tn,s)];
                Constraints = [Constraints, Qmess_each{m}(pn,k) <= Qmess_max * y_mess{m}(tn,s)];
                Constraints = [Constraints, Qmess_each{m}(pn,k) >= -Qmess_max * y_mess{m}(tn,s)];
            end
        end
    end

    % for c = 1:Nport
    %     tn = Coupling(c,1);
    %     pn = Coupling(c,2);
    %     for s = TN_state_idx
    %         Constraints = [Constraints, Pmess_PN(pn,k) <= Pmess_max*y_mess(tn,s)];
    %         Constraints = [Constraints, Qmess_PN(pn,k) <= Qmess_max*y_mess(tn,s)];
    %     end
    % end
    % 单台MESS总放电功率不能超过额定功率
    Constraints = [Constraints,sum(Pmess_each{m}(:,k)) <= Pmess_max];
    Constraints = [Constraints,sum(Qmess_each{m}(:,k)) <= Qmess_max];
    Constraints = [Constraints,sum(Qmess_each{m}(:,k)) >= -Qmess_max];
    % Constraints = [Constraints,sum(Pmess_PN(:,k)) <= Pmess_max];
    % Constraints = [Constraints,sum(Qmess_PN(:,k)) <= Qmess_max];
end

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
%% 8.1配电网络
U = value(U);Iij = value(Iij);Pij = value(Pij);Qij = value(Qij);Pg = value(Pg);
Zij = value(Zij);lamda = value(lamda);
% Fij = value(Fij);Wj = value(Wj);
Pes_c = value(Pes_c);Pes_dc = value(Pes_dc);Ees = value(Ees);
Pfc = value(Pfc);
%% 8.2交通网络
x1 = value(x_mess{1}); y1 = value(y_mess{1});
x2 = value(x_mess{2}); y2 = value(y_mess{2});
Pmess_1 = value(Pmess_each{1});
Pmess_2 = value(Pmess_each{2});
Pmess_PN = value(Pmess_PN); Qmess_PN = value(Qmess_PN);

end