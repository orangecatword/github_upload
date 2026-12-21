% 建立交替优化的大框架 交替优化算法

%% 调整氢储能成本为85后的对照实验结果
% idx = [6 30];
% vals = [0.2096 0.4274];
% idx_H = [9];
% vals_H = [0.8652];
% objective 1.3848 r_load 0.9804 Rps 0.9908

%% 1.设参数
idx_H = [8]; % 初始化氢储能配置情况
vals_H = [0.8];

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
    if abs(f1-f2) <= 1e-2
        break
    end
 end

