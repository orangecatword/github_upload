% 建立交替优化的大框架 交替优化算法

%% 1.设参数
% idx_H = [8 23]; % 初始化氢储能配置情况
% vals_H = [1 1];


% 对照试验1 case3的优化结果 2026.10.17
% [7,23,24,25] [0.4086,0.3277,0.3613,0.4350]
% 8 0.0504
% objective 0.1900
% r_load 0.9911
% Rps 0.9904

for i =1:10
    [idx_H,vals_H,f2] = EGWO_HESS(idx,vals);
    [idx,vals,f1]     = EGWO_BESS(idx_H,vals_H);
    if abs(f1-f2) <= 1e-3
        break
    end
end

