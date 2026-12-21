%% case3中 仅选择N-1 N-5故障 k-means仍然使用两个指标聚类
%% 故障边数选择
% 选择故障概率p=0.05, 同时明确"极端事件造成了至少一条线路故障"-这一概率用来选择主要故障场景
% 概率前五的故障断路数为N-1至N-5 它们的概率和超过了99%,
% 以它们的概率和为分母,它们的所占概率分别为:40.70% 33.20% 17.47% 6.67% 1.97%

% 存储断路情况
% Result1 = zeros(1000,1); 
% Result5 = zeros(1000,5); 
% 
% % 定义故障特征值
% S1 = zeros(1000,2);  
% S5 = zeros(1000,2); 
% 
% % Step 1. 导入或定义矩阵 
% m = 1;
% for i = 1:1000
%     % 通过1000组数据的随机抽样,得到故障线路
%     % 在选择故障线路时避开变电站故障情况
%     randNums1 = randperm(31, 1) + 1;
%     randNums5 = randperm(31, 5) + 1;
%     Result1(i, :) = randNums1;
%     Result5(i, :) = randNums5;
% 
%     [S1(i,1),S1(i,2)] = function_fault(Result1(i, :));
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
% N-1: 2; 30; 4; 24; 18                                                             对应概率: 0.029	0.438	0.110	0.126	0.297
% N-5: 6 4 23 14 20; 24 17 32 7 20; 16 9 10 29 7; 18 10 9 14 8; 22 28 17 9 31       对应概率: 0.316	0.357	0.179	0.039	0.109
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

