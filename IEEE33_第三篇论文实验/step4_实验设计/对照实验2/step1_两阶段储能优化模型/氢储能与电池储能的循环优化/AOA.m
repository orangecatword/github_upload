% 建立交替优化的大框架 交替优化算法

%% 1.设参数
idx_H = [8]; % 初始化氢储能配置情况
vals_H = [0.8];

% 对照实验2 的优化结果 2026.11.24
% idx = [16 18];
% vals = [0.2215,0.3059];
% idx_H = [8];
% vals_H = [0.8];
% objective 1.3766 r_load 0.9356 Rps 0.9791 X 1.0441 ob 0.3325 = 1.3766-1.0441
% ΔVavg 0.0088 ΔVmax 0.0156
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
    if abs(f1-f2) <= 2e-3
        break
    end
end
