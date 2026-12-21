% 建立交替优化的大框架 交替优化算法

%% 1.设参数
idx_H = [47 86 76 65]; % 初始化氢储能配置情况
vals_H = [5 5 5 5];

% 循环优化后的最优结果
f0 = 10;
idx0 = [8  13  25  44  47  65  78  86];
vals0 = [2.6039 2.4596 2.7944 2.5355 2.6156 2.9978 2.4492 3.9282];
idx_H0 = [47 86 76 65];
vals_H0 = [5 5 5 5];

% case1优化结果 2026.12.12
% idx = [3,8,18,36,44,67,78,108];
% vals = [2.3587,2.3787,2.3142,2.1830,2.1707,3.1806,2.0884,3.4236];
% idx_H = [13,25,65,73];
% vals_H = [4.9028,4.2831,4.1679,4.2591];
% objective 3.3497 r_load 0.9440 Rps 0.9410 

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

