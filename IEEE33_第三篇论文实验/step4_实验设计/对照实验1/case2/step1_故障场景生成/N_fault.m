 %% 故障边数选择
% 选择故障概率p=0.05, 同时明确"极端事件造成了至少一条线路故障"-这一概率用来选择主要故障场景
% 概率前五的故障断路数为N-1至N-5 它们的概率和超过了99%,
% 以它们的概率和为分母,它们的所占概率分别为:40.70% 33.20% 17.47% 6.67% 1.97%

% 存储断路情况
% Result1 = zeros(1000,1); 
% Result2 = zeros(1000,2); 
% Result3 = zeros(1000,3); 
% Result4 = zeros(1000,4); 
% Result5 = zeros(1000,5); 
% 
% % 定义故障特征值
% S1 = zeros(1000,2); 
% S2 = zeros(1000,2);
% S3 = zeros(1000,2); 
% S4 = zeros(1000,2); 
% S5 = zeros(1000,2); 
% 
% % Step 1. 导入或定义矩阵 
% m = 1;
% for i = 1:1000
%     % 通过1000组数据的随机抽样,得到故障线路
%     % randNums1 = randperm(32, 1);
%     % randNums2 = randperm(32, 2);
%     % randNums3 = randperm(32, 3);
%     % randNums4 = randperm(32, 4);  
%     % randNums5 = randperm(32, 5);
% 
%     % 在选择故障线路时避开变电站故障情况
%     randNums1 = randperm(31, 1) + 1;
%     randNums2 = randperm(31, 2) + 1;
%     randNums3 = randperm(31, 3) + 1;
%     randNums4 = randperm(31, 4) + 1;
%     randNums5 = randperm(31, 5) + 1;
%     Result1(i, :) = randNums1;
%     Result2(i, :) = randNums2;
%     Result3(i, :) = randNums3;
%     Result4(i, :) = randNums4;
%     Result5(i, :) = randNums5;
% 
%     [S1(i,1),S1(i,2)] = function_fault(Result1(i, :));
%     [S2(i,1),S2(i,2)] = function_fault(Result2(i, :));
%     [S3(i,1),S3(i,2)] = function_fault(Result3(i, :));
%     [S4(i,1),S4(i,2)] = function_fault(Result4(i, :));
%     [S5(i,1),S5(i,2)] = function_fault(Result5(i, :));
% end


%% Step 2. 找到最佳聚类数

% x = zeros(20,1); % 数据存储空间
% 
% for k = 2:20
%     [cluster_center,proportion,cluster_idx] = kmeans_lables(S1, k);
%     clut = 0; % 用以确定最佳聚类数
% 
%     fprintf('\n===== K-means 聚类结果 =====\n');
%     for i = 1:k
%         u = cluster_center(i,:);             % 每个聚类的均值
%         idx = find(cluster_idx == i);      % 该类样本索引
%         num = size(idx,1);                 % 记录每一类的样本数
%         vals = S1(idx,:);                % 该类样本值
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
%     plot(iterations, x(2:20,:), 'b-', 'LineWidth', 1.5); 
%     % 添加标题和坐标轴标签
%     title('不同聚类数下的距离内和');
%     xlabel('聚类数');
%     ylabel('距离内和');


%% 基于最佳聚类数进行聚类
% ChatGPT分析:从S1到S5 最佳聚类数分别为6 5 5 5 6
% 先统一为5 5 5 5 5 (已完成前两列的数据验证 13-7-17-4-3仍存在环路)
% N-1: 10; 32; 24; 19; 3                                                            对应概率: 0.547	0.093	0.134	0.098	0.128
% N-2: 17 20; 7 28; 21 26; 9 5; 4 2                                                 对应概率: 0.233	0.200	0.174	0.304	0.089
% N-3: 21 28 32; 7 22 32; 18 25 12; 3 22 10; 12 32 31                               对应概率: 0.121	0.409	0.219	0.154	0.097
% N-4: 22 15 25 12; 14 20 28 13; 11 21 18 20; 23 10 18 31; 29 3 21 22               对应概率: 0.098	0.215	0.084	0.367	0.236
% N-5: 7 24 15 18 11; 20 21 4 8 23; 18 19 8 12 10; 10 12 7 11 30; 10 17 25 22 15    对应概率: 0.336	0.338	0.030	0.177	0.119
T1 = S1(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T1, 5);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:5
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T1(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: %.4f\n',...
            cluster_center(i,1));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:%.4f\n',...
            nearest_val(1));
        fprintf('  具体故障情况:%d\n',Result1(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

T2 = S2(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T2, 5);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:5
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T2(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: %.4f\n',...
            cluster_center(i,1));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:%.4f\n',...
            nearest_val(1));
        fprintf('  具体故障情况:%d\n',Result2(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

T3 = S3(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T3, 5);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:5
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T3(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: %.4f\n',...
            cluster_center(i,1));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:%.4f\n',...
            nearest_val(1));
        fprintf('  具体故障情况:%d\n',Result3(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

T4 = S4(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T4, 5);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:5
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T4(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: %.4f\n',...
            cluster_center(i,1));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:%.4f\n',...
            nearest_val(1));
        fprintf('  具体故障情况:%d\n',Result4(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

T5 = S5(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T5, 5);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:5
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T5(idx,:);                % 该类样本值
        distance = sqrt(sum((vals-u).^2,2)); % 计算每个样本到中心距离
        [~,nearest]=min(distance);         % 找距离中心最近的样本
        nearest_val = vals(nearest,:);
        nearest_pos = idx(nearest);   

        % 输出信息
        fprintf('\n第 %d 类:\n', i);
        fprintf('  聚类中心坐标: %.4f\n',...
            cluster_center(i,1));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:%.4f\n',...
            nearest_val(1));
        fprintf('  具体故障情况:%d\n',Result5(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end    
