function [Constraints,Pmess_PN,H,Coupling] = ...
    build_TN_PN_coupling( ...
    mpc,y_mess,T_PN,Delta_t_PN,Delta_t_TN,Pmess_max)

% BUILD_TN_PN_COUPLING
% 建立Sioux Falls交通网络与IEEE33配电网之间的MESS耦合约束
%
% -------------------- 输入 --------------------
% mpc
%   IEEE33网络数据，例如：
%   mpc = case33bw2;
%
% y_mess
%   MESS交通节点位置变量
%
%   维度：
%   N_TN × (T_TN+1)
%
% T_PN
%   配电网运行时间区间数量
%   本文设置：
%   T_PN = 4
%
% Delta_t_PN
%   配电网时间步长
%   本文设置：
%   Delta_t_PN = 60 min
%
% Delta_t_TN
%   交通网时间步长
%   本文设置：
%   Delta_t_TN = 15 min
%
% Pmess_max
%   单台MESS最大放电功率
%
%   注意：
%   必须与IEEE33功率潮流模型采用相同单位
%
% -------------------- 输出 --------------------
% Constraints
%   TN-PN耦合约束
%
% Pmess_PN(n,k)
%   第k个PN时间段中，
%   MESS向IEEE33节点n注入的有功功率
%
% H
%   TN-PN固定连接矩阵
%
% Coupling
%   两网络接口表
%
%   第一列：TN节点
%   第二列：PN节点

%% 1. 网络规模
N_TN = size(y_mess,1);

Nstate_TN = size(y_mess,2);

T_TN = Nstate_TN - 1;

N_PN = size(mpc.bus,1);

%% 2. TN-PN固定接口
%
% TN3  <-> PN8
% TN10 <-> PN21
% TN14 <-> PN24
% TN24 <-> PN30
%% 耦合网络应避免和固定储能节点合并
Coupling = [
     3    25
    10    7
    14    31
    24    9
];

Nport = size(Coupling,1);

%% 3. 输入检查
if Delta_t_PN <= 0 || Delta_t_TN <= 0
    error('Delta_t_PN和Delta_t_TN必须大于0');
end

ratio = Delta_t_PN / Delta_t_TN;

if abs(ratio-round(ratio)) > 1e-9
    error('Delta_t_PN必须是Delta_t_TN的整数倍');
end

ratio = round(ratio);

if T_TN ~= T_PN * ratio
    error(['TN与PN总时间范围不一致：',...
        '要求T_TN = T_PN*(Delta_t_PN/Delta_t_TN)']);
end

if max(Coupling(:,1)) > N_TN
    error('Coupling中的TN节点编号超过交通网络节点数');
end

if max(Coupling(:,2)) > N_PN
    error('Coupling中的PN节点编号超过配电网节点数');
end

if Pmess_max <= 0
    error('Pmess_max必须大于0');
end

%% 4. 建立TN-PN连接矩阵H
%
% H(i,n)=1：
% TN节点i与PN节点n存在MESS接入接口

H = zeros(N_TN,N_PN);

for c = 1:Nport

    tn = Coupling(c,1);

    pn = Coupling(c,2);

    H(tn,pn) = 1;

end

%% 5. 定义MESS在IEEE33中的有功注入变量
%
% Pmess_PN：
%
% N_PN × T_PN
%
% 例如：
%
% 33 × 4

Pmess_PN = sdpvar(N_PN,T_PN,'full');

%% 6. 初始化约束
Constraints = [];

%% 7. MESS只允许放电，不允许出现负功率
Constraints = [Constraints,...
    Pmess_PN >= 0];

%% 8. 非TN-PN接口节点禁止MESS注入
PN_port_nodes = unique(Coupling(:,2));

PN_non_port = ...
    setdiff(1:N_PN,PN_port_nodes);

if ~isempty(PN_non_port)

    Constraints = [Constraints,...
        Pmess_PN(PN_non_port,:) == 0];

end

%% 9. TN-PN位置-功率耦合约束
%
% 当前设置：
%
% Delta_t_PN = 60 min
% Delta_t_TN = 15 min
%
% 所以：
%
% ratio = 4
%
% PN时段1：[0,60] min
% 对应TN状态：
% y(:,1:5)
%
% PN时段2：[60,120] min
% 对应TN状态：
% y(:,5:9)
%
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

for k = 1:T_PN

    % 当前PN时间段所覆盖的TN状态
    state_start = ...
        (k-1)*ratio + 1;

    state_end = ...
        k*ratio + 1;

    TN_state_idx = ...
        state_start:state_end;

    %% 对每一个TN-PN接口建立耦合约束
    for c = 1:Nport

        tn = Coupling(c,1);

        pn = Coupling(c,2);

        for s = TN_state_idx

            Constraints = [Constraints,...
                Pmess_PN(pn,k) <= ...
                Pmess_max*y_mess(tn,s)];

        end

    end

    %% 单台MESS总放电功率不能超过额定功率
    Constraints = [Constraints,...
        sum(Pmess_PN(:,k)) <= Pmess_max];

end

end