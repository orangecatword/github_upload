%% function_up中
%% 进一步调整氢储能成本至85
% 1.固定电池储能下的优化结果
% idx = [6 32];
% vals = [0.3 0.3]; 
% idx_H = [30];
% vals_H = [0.77403]; 
% objective 1.3884 r_load 0.9467 Rps 0.9781

% idx = [6 32];
% vals = [0.4 0.4]; 
% idx_H = [7];
% vals_H = [0.67023]; 
% objective 1.3869 r_load 0.9834 Rps 0.9945

% idx = [6 32];
% vals = [0.5 0.5]; 
% idx_H = [9];
% vals_H = [0.48797]; 
% objective 1.3977 r_load 0.9892 Rps 0.9949

% 2.其他参数下的最优解实验代入 2026.11.20
% 2026.11.11的数据
% idx = [30];
% vals = [0.3266]; 
% idx_H = [6];
% vals_H = [0.7974]; 
% objective 1.3748 r_load 0.8639 Rps 0.9521
% idx = [9];
% vals = [0.3996]; 
% idx_H = [8];
% vals_H = [0.7991]; 
% objective 1.3816 r_load 0.8869 Rps 0.9497
% idx = [7 30];
% vals = [0.3964 0.3442]; 
% idx_H = [31];
% vals_H = [0.7605]; 
% objective 1.3993 r_load 0.9858 Rps 0.9905


% 2026.11.12-14的数据
% idx = [9 32];
% vals = [0.3795 0.3657]; 
% idx_H = [6];
% vals_H = [0.7560]; 
% objective 1.3836 r_load 0.9932 Rps 0.9948
% idx = [7 31];
% vals = [0.46 0.3228]; 
% idx_H = [6];
% vals_H = [0.7198]; 
% objective 1.3882 r_load 0.9927 Rps 0.9940
% idx = [9  30];
% vals = [0.36748     0.33487];
% idx_H = [6];
% vals_H = [0.76412]; 
% objective 1.3848 r_load 0.9804 Rps 0.9908

%% 基准实验的AOA
%% 调整氢储能成本为85后继续实验
% idx = [25 30];
% vals = [0.1609 0.1733];
% idx_H = [6];
% vals_H = [0.9999];
% objective 1.3701 r_load 0.9357 Rps 0.9740

% idx = [7 31];
% vals = [0.3084 0.3383];
% idx_H = [9];
% vals_H = [0.8053];
% objective 1.3772 r_load 0.9779 Rps 0.9937

%% 暂时选择此结果作为优化最优解
% idx = [9 32];
% vals = [0.2363 0.3316];
% idx_H = [7];
% vals_H = [0.8911];
% objective 1.3731 r_load 0.9800 0.9873(更换三个电池储能配置节点后节点故障恢复率的提升)Rps 0.9942 X 1.1434 ob 0.2297 = 1.3731-1.1434

% idx = [24 31];
% vals = [0.2010 0.2772];
% idx_H = [9];
% vals_H = [0.9616];
% objective 1.3707 r_load 0.9727 Rps 0.9936
