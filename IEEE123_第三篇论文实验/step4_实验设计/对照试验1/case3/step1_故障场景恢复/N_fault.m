%% 故障边数选择 122*0.05=6.1 仅选择N-6 N-7故障
%% 故障概率也需要重新计算
% 选择故障概率p=0.05, 同时明确"极端事件造成了至少一条线路故障"-这一概率用来选择主要故障场景
% 概率前十的故障断路数为N-(6,5,7,4,8,3,9,10,2,11) 它们的概率和超过了95%,
% 以它们的概率和为分母,它们的所占概率分别为:17.03,16.59,14.85,13.36,11.24,8.53,7.49,4.46,4.05,2.39%

% 存储断路情况
% Result1 = zeros(1000,6); 
% Result3 = zeros(1000,7); 
% 
% % 定义故障特征值
% S1 = zeros(1000,2); 
% S3 = zeros(1000,2); 
% 
% % Step 1. 导入或定义矩阵 
% m = 1;
% for i = 1:1000
%     % 通过1000组数据的随机抽样,得到故障线路
%     % 在选择故障线路时避开变电站故障情况,变电站支路并非支路1
%     randNums1 = randperm(122, 6);
%     randNums3 = randperm(122, 7);
% 
%     Result1(i, :) = randNums1;
%     Result3(i, :) = randNums3;
% 
%     [S1(i,1),S1(i,2)] = function_fault(Result1(i, :));
%     [S3(i,1),S3(i,2)] = function_fault(Result3(i, :));
% end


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


%% 基于最佳聚类数进行聚类 
% N-6: 取4 42 103 23 25 63 10; 42 52 96 17 72 109; 31 121 113 66 108 75; 83 81 15 49 33 84         对应概率: 0.257 0.167 0.284 0.292
% N-7: 取4 72 10 24 93 42 99 16; 55 62 73 106 15 34 8; 109 57 71 2 86 49 14; 45 107 90 50 108 12 22对应概率: 0.343 0.232 0.137 0.288

T1 = S1(:,1);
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
        fprintf('  聚类中心坐标: %.4f\n',...
            cluster_center(i,1));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:%.4f\n',...
            nearest_val(1));
        fprintf('  具体故障情况:%d\n',Result1(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

T3 = S3(:,1);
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
        fprintf('  聚类中心坐标: %.4f\n',...
            cluster_center(i,1));
        fprintf('  最接近中心的原始值: %.4f\n', nearest_val(:));
        fprintf('  最近中心的原始坐标:%.4f\n',...
            nearest_val(1));
        fprintf('  具体故障情况:%d\n',Result3(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

