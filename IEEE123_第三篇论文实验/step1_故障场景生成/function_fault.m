%% 断开不同边数下的故障特征量

function[F_L, L_reach] = function_fault(Result)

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

% 选取9时作为故障隔离时间
pload = pload(:,9);
qload = qload(:,9);
branch = mpc.branch;
r=branch(:,3);         
x=branch(:,4);            
T = 1; %时段数为24小时-改为1小时,故障特征量计算只考虑故障隔离时段
nb = 123;%节点数
nl = 124;%支路数
% nc = 2; %联络开关数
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

%% 验证节点重要性-学校,医院等关键场所赋予更高权重
Importance = [3	 1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	1	10	10	10	1	3	1	1	1	1	1	1	1	1	1	1	1	1	1	10	10	1	1	1	1	1	1	1	1	1	10	1	1	1	1	1	1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1];
[A, W] = node_importance(branch(1:122,1:2),Importance,pload);

%% 1. 重新定义物理出力限值(Gemini新加入)
% 初始化所有节点出力上限为 0
Pgmax = zeros(nb, T); 
Qgmax = zeros(nb, T);

% (1) 主网节点 (节点 1)
Pgmax(114, :) = 0.9;
Qgmax(114, :) = 0.9;

%% 除去风光电源
% (2) 定义分布式电源 (DER) 的物理容量
% 建议容量设得略大于风光出力的峰值，以防逆变器限功率
% 根据Case33bw,参照之前的分析：风机峰值约 1.5MW (0.15pu)，光伏峰值约 1MW (0.1pu)
% pv_nodes = [7, 27];
% wt_nodes = 12;
% Pgmax(pv_nodes, :) = 0.03; 
% Qgmax(pv_nodes, :) = 0.03; % 给予一定的无功补偿空间
% Pgmax(wt_nodes, :) = 0.03; 
% Qgmax(wt_nodes, :) = 0.03;

%% 2.设变量
U = sdpvar(nb,T);%电压的平方
Iij = sdpvar(nl,T);%电流的平方
Pij = sdpvar(nl,T);%线路有功
Qij = sdpvar(nl,T);%线路无功
Pg = sdpvar(nb,T);%发电机有功
Qg = sdpvar(nb,T);%发电机无功
P = sdpvar(nb,T);
Q = sdpvar(nb,T);

u = binvar(nb,T);% 定义节点连通变量-判断节点是否正常运行
lamda=sdpvar(123,T,'full');% 负荷损失的状态变量
Zij=binvar(nl,T); % 网架结构               

%% 3.设约束
Constraints = [];

%% 潮流约束
%节点功率约束
Constraints = [Constraints, pload.*lamda - Pg  == upstream*Pij - upstream*(Iij.*(r*ones(1,T))) - dnstream*Pij];
Constraints = [Constraints, qload.*lamda - Qg  == upstream*Qij - upstream*(Iij.*(x*ones(1,T))) - dnstream*Qij];%节点注入无功

% 节点电压约束
m = 1.06*1.06 - 0.94*0.94;
M = (ones(nl,T) - Zij)*m;             
Constraints = [Constraints, U(branch(:,1),:) - U(branch(:,2),:) <= M + 2*(r*ones(1,T)).*Pij + 2*(x*ones(1,T)).*Qij - ((r.^2 + x.^2))*ones(1,T).*Iij];
Constraints = [Constraints, U(branch(:,1),:) - U(branch(:,2),:) >= -M + 2*(r*ones(1,T)).*Pij + 2*(x*ones(1,T)).*Qij - ((r.^2 + x.^2))*ones(1,T).*Iij];
% 如果节点在线，电压在常规范围；如果节点离线，电压固定在 1.0
% 这能极大地辅助求解器收敛
V_nominal = 1.0^2;
%% Gemini建议-给离线节点的电压更大的自由度，而不是固定死-"虚拟电压"充当了数学缓冲垫
Constraints = [Constraints, u*(0.94^2) + (1-u)*(0.94^2) <= U, U <= u*(1.06^2) + (1-u)*(1.06^2)]; 
%节点电压约束               
Constraints = [Constraints, U(114, :) == 1.0]; % 首节点电压为1 
%% 商品流约束-问题：出现了环流情况
% 论文观点为,除开故障状况,否则124条主干支路无法随便关断
pg_st = [114];
% Fij=sdpvar(37,T,'full'); 
% Wj=sdpvar(4,T,'full'); 
% M_2=50;
for t=1:T
    for k=1:123
        if ~ismember(k,pg_st)
            % node_out=branch(:,1)==k;
            node_in=branch(:,2)==k;
            % Constraints=[Constraints,sum(Fij(node_out,t))-sum(Fij(node_in,t))==-u(k,t)];
            % Constraints = [Constraints, u(k,t) >= Iij(node_out, t)];
            Constraints = [Constraints, u(k,t) >= Iij(node_in, t)];
        else
            % node_out=branch(:,1)==k;
            % node_in=branch(:,2)==k;
            % Constraints=[Constraints,sum(Fij(node_out,t))-sum(Fij(node_in,t))==Wj(pg_st==k,t)-u(k,t)];
            Constraints = [Constraints, u(pg_st,t) == 1];
        end     
    end
    % Constraints=[Constraints,sum(Zij,1) <= sum(u,1)-1]; % (新增)防止环流的点边约束   
    Constraints=[Constraints,Zij(Result,t) == 0];  
end
Constraints=[Constraints,sum(Zij,1) == 122-size(Result, 2)];
Constraints=[Constraints,sum(Zij(1:122,:),1) == 122-size(Result, 2)]; 
% Constraints=[Constraints,-M_2.*Zij<=Fij,Fij<=M_2.*Zij];
% Constraints=[Constraints,-M_2.*(2-Zij)<=Fij,Fij<=M_2.*(2-Zij)];

% for i = 1:size(pg_st, 2)
%     node_idx = pg_st(i);
%     % 只要该 DER 节点在线，其供应量 Wj 就必须至少为 1（供应自己）
%     Constraints = [Constraints, Wj(i, :) >= u(node_idx, :)];
% end
% Constraints = [Constraints, 0 <= Wj, Wj <= M_2 .* u(pg_st, :)];
% for t = 1:T
%     Constraints = [Constraints, sum(Wj(:,t)) == sum(u(:,t))];
% end

%二阶锥约束  
for i = 1:124
    for t = 1:T
        Constraints = [Constraints;
            cone([2*Pij(i,t); 2*Qij(i,t);Iij(i,t) - U(branch(i,1),t)], Iij(i,t) + U(branch(i,1),t))]; 
    end
end

%% 通用约束
%发电机功率约束           
% Constraints = [Constraints, -Pgmax.*u <= Pg,Pg <= u .* Pgmax,-Qgmax.*u <= Qg,Qg <= u .* Qgmax];
Constraints = [Constraints, 0 <= Pg,Pg <= u .* Pgmax,-Qgmax.*u <= Qg,Qg <= u .* Qgmax];

%%
%支路电流约束-加上这个约束运算速度过慢
Constraints = [Constraints, 0 <= Iij,Iij <= 1.1*Zij];
%支路功率约束
Constraints = [Constraints, -1.1*Zij <= Pij,Pij <= 1.1*Zij];
% 不能给支路无功功率施加约束
Constraints = [Constraints, -1.1*Zij <= Qij,Qij <= 1.1*Zij];
% 负荷损失的状态变量
Constraints=[Constraints,0<=lamda,lamda<=u];

% 定义负荷重要程度
Importance = [3	 1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	1	10	10	10	1	3	1	1	1	1	1	1	1	1	1	1	1	1	1	10	10	1	1	1	1	1	1	1	1	1	10	1	1	1	1	1	1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	3	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1	1];
% 定义各种成本(单位:美元/千瓦时=万美元/10MWh)
pload_cost = 3.5;
ploss_cost = 0.08;

%% 4.设目标函数-应该为故障特征量
% 目标函数-负荷指标
ob1 = sum(sum((pload-lamda.*pload).*(Importance'*ones(1,T))));
ob2 = sum(sum(pload.*(Importance'*ones(1,T))));
F_L = ob1/ob2; % 包含权重的负荷损失率

% 目标函数-拓扑指标
[L_reach] = calculate_L_reach(Result, branch(1:122,1:2)); % 节点可达性

%% 5.设求解器
% tic
ops = sdpsettings('solver', 'cplex', 'verbose', 0);
ops.cplex.preprocessing.presolve = 1; % 启用预处理
% ops.cplex.workmem = 8192;  % 8GB
ops.cplex.workmem = 4096; 
ops.cplex.mip.tolerances.mipgap = 0.0001;  % 放宽最优间隙
% ops.cplex.parallel = 1;  % 启用并行计算
ops.cplex.mip.strategy.search = 1;  % 使用动态搜索
ops.cplex.parallel = 0;       % ⭐ 关键 禁用 CPLEX 内部并行
ops.cplex.nodefileind = 2;    % 启用节点压缩磁盘文件
ops.cplex.mip.strategy.heuristicfreq = 50; % 调整启发式频率

% 新加入
ops.cplex.threads = 1;        % ⭐ 关键 限制每个 CPLEX 求解器仅用 1 线程
ops.cplex.parallel = 0;       % ⭐ 关键 禁用 CPLEX 内部并行
ops.cplex.nodefileind = 2;    % 启用节点压缩磁盘文件

sol=optimize(Constraints,ob1,ops);

F_L = value(F_L);

%% 6.分析错误标志
if sol.problem == 0
    disp('succcessful solved');
else
    disp('error');
    yalmiperror(sol.problem)
end
%% 7.得到运行结果
U = value(U);Iij = value(Iij);Pij = value(Pij);Qij = value(Qij);Pg = value(Pg);
Zij = value(Zij);lamda = value(lamda);
% Fij = value(Fij);Wj = value(Wj);
u = value(u);
P = value(pload.*lamda - Pg);
Q = value(qload.*lamda - Qg);

end