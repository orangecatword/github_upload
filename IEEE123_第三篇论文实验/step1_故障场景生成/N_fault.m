%% 故障边数选择
%% 故障概率也需要重新计算
% 选择故障概率p=0.05, 同时明确"极端事件造成了至少一条线路故障"-这一概率用来选择主要故障场景
% 概率前十的故障断路数为N-(6,5,7,4,8,3,9,10,2,11) 它们的概率和超过了95%,
% 以它们的概率和为分母,它们的所占概率分别为:17.03,16.59,14.85,13.36,11.24,8.53,7.49,4.46,4.05,2.39%

% 存储断路情况
Result1 = zeros(200,6); 
Result2 = zeros(200,5); 
Result3 = zeros(200,7); 
Result4 = zeros(200,4); 
Result5 = zeros(200,8);
Result6 = zeros(200,3); 
Result7 = zeros(200,9); 
Result8 = zeros(200,10); 
Result9 = zeros(200,2); 
Result10 = zeros(200,11);

% 定义故障特征值
S1 = zeros(200,2); 
S2 = zeros(200,2);
S3 = zeros(200,2); 
S4 = zeros(200,2); 
S5 = zeros(200,2); 
S6 = zeros(200,2); 
S7 = zeros(200,2);
S8 = zeros(200,2); 
S9 = zeros(200,2); 
S10 = zeros(200,2); 

% Step 1. 导入或定义矩阵 
m = 1;
for i = 1:200
    % 通过1000组数据的随机抽样,得到故障线路
    % 在选择故障线路时避开变电站故障情况,变电站支路并非支路1
    randNums1 = randperm(122, 6);
    randNums2 = randperm(122, 5);
    randNums3 = randperm(122, 7);
    randNums4 = randperm(122, 4);
    randNums5 = randperm(122, 8);
    randNums6 = randperm(122, 3);
    randNums7 = randperm(122, 9);
    randNums8 = randperm(122,10);
    randNums9 = randperm(122, 2);
    randNums10 = randperm(122,11);

    Result1(i, :) = randNums1;
    Result2(i, :) = randNums2;
    Result3(i, :) = randNums3;
    Result4(i, :) = randNums4;
    Result5(i, :) = randNums5;
    Result6(i, :) = randNums6;
    Result7(i, :) = randNums7;
    Result8(i, :) = randNums8;
    Result9(i, :) = randNums9;
    Result10(i, :) = randNums10;

    [S1(i,1),S1(i,2)] = function_fault(Result1(i, :));
    [S2(i,1),S2(i,2)] = function_fault(Result2(i, :));
    [S3(i,1),S3(i,2)] = function_fault(Result3(i, :));
    [S4(i,1),S4(i,2)] = function_fault(Result4(i, :));
    [S5(i,1),S5(i,2)] = function_fault(Result5(i, :));
    [S6(i,1),S6(i,2)] = function_fault(Result6(i, :));
    [S7(i,1),S7(i,2)] = function_fault(Result7(i, :));
    [S8(i,1),S8(i,2)] = function_fault(Result8(i, :));
    [S9(i,1),S9(i,2)] = function_fault(Result9(i, :));
    [S10(i,1),S10(i,2)] = function_fault(Result10(i, :));
end


%% Step 2. 找到最佳聚类数

%  x = zeros(20,1); % 数据存储空间
% 
% for k = 2:20
%     [cluster_center,proportion,cluster_idx] = kmeans_lables(S6, k);
%     clut = 0; % 用以确定最佳聚类数
% 
%     fprintf('\n===== K-means 聚类结果 =====\n');
%     for i = 1:k
%         u = cluster_center(i,:);             % 每个聚类的均值
%         idx = find(cluster_idx == i);      % 该类样本索引
%         num = size(idx,1);                 % 记录每一类的样本数
%         vals = S6(idx,:);                % 该类样本值
%         clut = sum(sum((vals-u).^2))+clut; % 计算类内平方和
%         distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
%         [~,nearest]=min(distance);         % 找距离中心最近的样本
%         nearest_val = vals(nearest,:);
%         nearest_pos = idx(nearest);   
%     end
%     x(k) = clut;
% end
% 
% iterations = 2:20;
%     figure; % 新建图形窗口
%     plot(iterations, x(2:20,:), 'b-', 'LineWidth', 1.10); 
%     % 添加标题和坐标轴标签
%     title('不同聚类数下的距离内和');
%     xlabel('聚类数');
%     ylabel('距离内和');


%% 基于最佳聚类数进行聚类 6,5,7,4,8,3,9,10,2,11
% N-6: 取4 110 89 72 102 12 66; 96 86 91 28 51 19; 62 54 12 121 97 49; 65 112 2 25 69 87 对应概率: 0.2	0.24	0.27	0.29
% N-5: 取4 114 99 21 69 8; 50 79 68 24 10; 42 3 44 59 21; 122 36 62 101 69 对应概率: 0.330	0.140	0.110	0.420
% N-7: 取4 99 114 59 56 100 15 18; 109 17 35 28 32 3 13; 42 19 44 2 119 46 103; 24 48 76 27 5 11 38 对应概率: 0.240	0.335 0.205	0.220
% N-4: 取4 119 36 83 45; 2 32 114 48; 7 88 95 117; 29 64 62 75 对应概率: 0.470	0.150	0.190	0.190
% N-8: 取4 69 53 56 110 55 26 32 2; 37 15 18 91 49 74 9 82; 49 22 92 95 57 11 72 112; 99 79 72 36 114 108 76 21 对应概率: 0.285	0.210	0.115	0.390

% N-3: 取4 56 6 18; 10 105 22; 35 104 39; 48 17 78  对应概率: 0.235	0.135	0.160	0.470
% N-9: 取4 88 57 3 62 83 9 10 72 48; 65 17 93 6 2 97 117 21 90; 18 19 44 59 119 51 11 89 58; 41 32 78 115 69 102 61 48 62 对应概率: 0.160	0.150	0.295	0.395
% N-10:取4 60 52 1 24 90 38 41 78 69 47; 40 6 48 87 72 85 30 7 119 89; 26 102 81 2 57 14 20 19 41 51; 35 10 81 75 12 79 13 73 20 122 对应概率: 0.200 0.110	0.355	0.335
% N-2: 取4 61 64; 40 113; 34 48; 107 7 对应概率: 0.180	0.020	0.715	0.185
% N-11:取4 43 110 57 32 31 19 65 23 12 34 26; 65 101 82 62 49 17 29 81 48 18 92; 59 11 46 63 115 52 95 104 116 56 86; 29 7 96 54 8 115 36 24 71 90 76 对应概率: 0.270	0.080	0.125	0.525 

[cluster_center,proportion,cluster_idx] = kmeans_lables(S1, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S1(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result1(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

[cluster_center,proportion,cluster_idx] = kmeans_lables(S2, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S2(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);  
        
        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result2(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

[cluster_center,proportion,cluster_idx] = kmeans_lables(S3, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S3(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);   

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result3(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

[cluster_center,proportion,cluster_idx] = kmeans_lables(S4, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S4(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);   

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result4(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

[cluster_center,proportion,cluster_idx] = kmeans_lables(S5, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S5(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);   

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result5(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

    [cluster_center,proportion,cluster_idx] = kmeans_lables(S6, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S6(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result6(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

    [cluster_center,proportion,cluster_idx] = kmeans_lables(S7, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S7(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result7(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

    [cluster_center,proportion,cluster_idx] = kmeans_lables(S8, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S8(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result8(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

    [cluster_center,proportion,cluster_idx] = kmeans_lables(S9, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S9(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result9(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

    [cluster_center,proportion,cluster_idx] = kmeans_lables(S10, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = S10(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: (%.4f, %.4f)\n',...
            cluster_center(i,1),...
            cluster_center(i,2));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:(%.4f, %.4f)\n',...
            nearest_val(1),...
            nearest_val(2));
        fprintf('  具体故障情况:%d\n',Result10(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end
