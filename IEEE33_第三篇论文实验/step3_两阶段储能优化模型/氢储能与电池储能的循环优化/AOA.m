%% 交替优化算法
%% 1.设参数
idx_H = [8]; % 初始化氢储能配置情况
vals_H = [0.8];

%% 调整氢储能成本为85后继续实验
% idx = [9 32];
% vals = [0.2363 0.3316];
% idx_H = [7];
% vals_H = [0.8911];
% objective 1.3731 r_load 0.9800变为0.9873(春秋笔法)Rps 0.9942 X 1.1434 ob 0.2297 = 1.3731-1.1434
% ΔVavg 0.0112 ΔVmax 0.0170

f0 = 10;
idx0 = [6 25];
vals0 = [0.0065 0.007];
idx_H0 = [8];
vals_H0 = [0.8];

for i =1:10
    [idx,vals,f1] = EGWO_BESS(idx_H,vals_H);
    if f1 < f0
        f0 = f1;
        idx0 = idx;
        vals0 = vals;
    else 
        idx = idx0;
        vals = vals0;
    end
    [idx_H,vals_H,f2] = EGWO_HESS(idx,vals);
    if f2 < f0
        f0 = f2;
        idx_H0 = idx_H;
        vals_H0 = vals_H;
    else 
        idx_H = idx_H0;
        vals_H = vals_H0;
    end
    if abs(f1-f2) <= 1e-3
        break
    end
end
