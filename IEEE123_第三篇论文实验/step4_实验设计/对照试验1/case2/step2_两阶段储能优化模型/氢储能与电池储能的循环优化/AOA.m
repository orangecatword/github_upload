%% 对照试验1case2优化结果 2026.12.18
idx = [8,18,36,42,50,67,73,108];
vals = [2.9998,2.8935,2.0216,2.9283,3.2449,2.1308,2.0046,2.0432];
idx_H =  [13,25,65,89];
vals_H = [4.1644,4.0339,4.2800,5.4333];
% objective 3.4814 r_load 0.9131 Rps 0.9172 

%% 1. 已知最优完整配置
% 注意：f0 必须恰好对应下面这组 (idx0, vals0, idx_H0, vals_H0)
% 如果 10 只是人为设定的上界，请改用总目标函数重新计算初始完整配置的目标值。
f0 = 10;
idx0 = [8 13 25 44 47 65 78 86];
vals0 = [2.6039 2.4596 2.7944 2.5355 2.6156 2.9978 2.4492 3.9282];
idx_H0 = [47 86 76 65];
vals_H0 = [5 5 5 5];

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