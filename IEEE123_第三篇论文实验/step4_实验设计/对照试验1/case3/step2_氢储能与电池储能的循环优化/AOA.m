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

% case3优化结果 2026.12.14
idx = [18,54,65,73,76,78,89,108];
vals = [2.2910,2.3067,2.2727,2.6043,2.0470,3.1975,2.3458,2.6434];
idx_H = [36  42  63  67];
vals_H = [5.2048 4.2388 5.7697 5.4732];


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

