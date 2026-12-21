% 建立交替优化的大框架 交替优化算法

% 主实验优化结果(非完整版) 2026.12.13
% idx = [18,25,36,42,50,73,78,89];
% vals =  [2.8089,2.1707,4.9017,2.2268,2.4435,2.4976,2.3718,2.0213];
% idx_H = [13,65,76,86];
% vals_H = [4.1185,5.2991,4.2210,4.4850];
% objective 3.5056 r_load 0.9386 Rps 0.9275 

% 主实验优化结果 2026.12.14
% idx = [8,25,36,63,67,73,78,108];
% vals = [2.5090,2.0689,4.3042,2.2336,2.5927,2.3436,2.4611,3.4013];
% idx_H = [3,42,44,86];
% vals_H = [4.0862,6.1195,5.0506,4.3432];
% objective 3.6375 r_load 0.9419 Rps 0.9402 

% 主实验优化结果2 2026.12.19
idx = [13,25,47,50,54,63,65,73];
vals =  [2.4647,2.9757,3.5047,2.1170,2.2135,2.0152,2.4864,2.2362];
idx_H = [3,78,89,108];
vals_H = [4.4342,4.0968,4.1260,4.1441];

%% 1. 已知最优完整配置
% 注意：f0 必须恰好对应下面这组 (idx0, vals0, idx_H0, vals_H0)
% 如果 10 只是人为设定的上界，请改用总目标函数重新计算初始完整配置的目标值。
f0 = 10;
idx0 = [13,25,47,50,54,63,65,73];
vals0 = [2.4647,2.9757,3.5047,2.1170,2.2135,2.0152,2.4864,2.2362];
idx_H0 = [3,78,89,108];
vals_H0 = [4.4342,4.0968,4.1260,4.1441];

% 工作状态必须从同一组最优完整配置开始，不能再用另一组 idx_H
idx = idx0; vals = vals0;
idx_H = idx_H0; vals_H = vals_H0;

maxRounds = 6;       % 可先用 6；若 hist 显示后面仍在明显下降，再调到 8/10
tolRel    = 1e-4;    % 相对改进阈值
patience  = 2;       % 连续多少轮没有显著改进就停止

anchorF = f0;        % 上一次取得显著改进时的最优值
stall   = 0;
hist    = nan(maxRounds, 4);

for k = 1:maxRounds
    Fprev = f0;

% ---------- BESS 子问题 ----------
[idxC, valsC, f1] = EGWO_BESS(idx_H, vals_H);

if f1 < f0
    f0 = f1;
    idx0 = idxC;
    vals0 = valsC;
end
% 无论接受还是拒绝，都传给 HESS 一个与当前最优一致的 BESS 配置
idx = idx0; vals = vals0;

% ---------- HESS 子问题 ----------
[idxHC, valsHC, f2] = EGWO_HESS(idx, vals);

if f2 < f0
    f0 = f2;
    idx_H0 = idxHC;
    vals_H0 = valsHC;
end
idx_H = idx_H0; vals_H = vals_H0;

hist(k,:) = [f1, f2, f0, Fprev];

% ---------- 以“最优值是否还在改进”判断收敛 ----------
if f0 < anchorF - tolRel * max(1, abs(anchorF))
    anchorF = f0;
    stall = 0;
else
    stall = stall + 1;
end

if stall >= patience
    break;
end

end

%% 3. 最终输出：全局最优完整配置
idx = idx0; vals = vals0;
idx_H = idx_H0; vals_H = vals_H0;

f = f0;          % 推荐使用这个变量作为最终最优目标

f2_last = f2;    % 最后一轮 HESS 候选值，可能大于 f0，仅用于诊断
f2 = f0;         % 兼容原脚本：最终对外使用的 f2 改为最优值
