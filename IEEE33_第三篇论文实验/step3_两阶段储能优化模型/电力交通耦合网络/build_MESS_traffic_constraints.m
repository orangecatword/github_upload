function [Constraints,y_mess,x_mess,travel_step] = build_MESS_traffic_constraints(traffic)

% BUILD_MESS_TRAFFIC_CONSTRAINTS
% 建立MESS在Sioux Falls交通网络中的移动约束
%
% 输入：
% traffic        Sioux Falls交通网络结构体
% T              总时间步数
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


%% 1. 基础参数
branch_t = traffic.branch;
Nnode = traffic.n_node;
Nlink = traffic.n_link;

from = branch_t(:,traffic.col.from);
to = branch_t(:,traffic.col.to);
t0 = branch_t(:,traffic.col.t0);

%% 2.上级变量输入
init_node = 1; % 一台MESS的初始位置
T_TN = 16; % 和配电网端对接 16 = 4*4,以15min为每个时间步对应的实际时间
Delta_t_TN = 15;
t0_scale = 5; % 5为chatgpt建议取值
Nmess = length(init_node);
road_available = ones(Nlink,T_TN);


%% 3. 道路实际行驶时间
travel_time = t0_scale .* t0;

%% 4. 转换为离散时间步
travel_step = ceil(travel_time ./ Delta_t_TN);
travel_step = max(travel_step,ones(Nlink,1));

%% 5. 定义YALMIP变量
y_mess = binvar(Nnode,T_TN+1,'full'); % 从0时刻到16时刻历经17个位置
x_mess = binvar(Nlink,T_TN,'full');


%% 6. 初始化约束
Constraints = [];

%% 7. MESS初始位置约束
    y0 = zeros(Nnode,1);
    y0(init_node) = 1;
    Constraints = [Constraints, y_mess(:,1) == y0];

%% 8. 每台MESS同一时刻最多位于一个节点
% 当MESS位于道路中时，sum(y_mess(:,t))=0
    Constraints = [Constraints, sum(y_mess,1) <= 1];
%% 9. 道路故障约束
% road_available(l,t)=0时，禁止进入道路l
    Constraints = [Constraints, x_mess(:) <= road_available(:)];

%% 10. 只有位于某节点时，MESS才能从该节点出发
% sum_{l∈out(i)} x(m,l,t) <= y(m,i,t)
for t = 1:T_TN
    for i = 1:Nnode
        out_idx = find(from == i);
        if ~isempty(out_idx)
            Constraints = [Constraints, sum(x_mess(out_idx,t)) <= y_mess(i,t)];
        end
    end
end


%% 11. 禁止在仿真时间结束后才到达
% 要求：t + travel_step(l) <= T_TN
for l = 1:Nlink
    latest_depart = T_TN + 1 - travel_step(l);
    if latest_depart < T_TN
        first_forbidden = max(1,latest_depart + 1);
        Constraints = [Constraints, x_mess(l,first_forbidden:T_TN) == 0];
    end
end

%% 12. MESS节点状态动态约束
% y(i,t+1)
% = y(i,t)
% - 当前从节点i离开的MESS
% + 当前到达节点i的MESS

for t = 1:T_TN
    for i = 1:Nnode
        % 从节点i离开的MESS
        out_idx = find(from == i);
        outflow = 0;

        if ~isempty(out_idx)
            outflow = sum(x_mess(out_idx,t));
        end
        % 在t+1时刻到达节点i的MESS
        in_idx = find(to == i);
        inflow = 0;

        for kk = 1:length(in_idx)
            l = in_idx(kk);
            departure_time = t + 1 - travel_step(l);

            if departure_time >= 1
                inflow = inflow + x_mess(l,departure_time);
            end
        end
        % 节点状态更新
        Constraints = [Constraints, y_mess(i,t+1) == y_mess(i,t) - outflow + inflow];
    end
end

end