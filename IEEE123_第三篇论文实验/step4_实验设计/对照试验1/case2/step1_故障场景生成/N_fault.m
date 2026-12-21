%% 故障边数选择
%% 故障概率也需要重新计算
% 选择故障概率p=0.05, 同时明确"极端事件造成了至少一条线路故障"-这一概率用来选择主要故障场景
% 概率前十的故障断路数为N-(6,5,7,4,8,3,9,10,2,11) 它们的概率和超过了95%,
% 以它们的概率和为分母,它们的所占概率分别为:17.03,16.59,14.85,13.36,11.24,8.53,7.49,4.46,4.05,2.39%

% 存储断路情况
Result1 = zeros(1000,6); 
Result2 = zeros(1000,5); 
Result3 = zeros(1000,7); 
Result4 = zeros(1000,4); 
Result5 = zeros(1000,8);
Result6 = zeros(1000,3); 
Result7 = zeros(1000,9); 
Result8 = zeros(1000,10); 
Result9 = zeros(1000,2); 
Result10 = zeros(1000,11);

% 定义故障特征值
S1 = zeros(1000,2); 
S2 = zeros(1000,2);
S3 = zeros(1000,2); 
S4 = zeros(1000,2); 
S5 = zeros(1000,2); 
S6 = zeros(1000,2); 
S7 = zeros(1000,2);
S8 = zeros(1000,2); 
S9 = zeros(1000,2); 
S10 = zeros(1000,2); 

% Step 1. 导入或定义矩阵 
m = 1;
for i = 1:1000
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
% N-6: 取4类 26 90 49 62 84 117 ; 114 118 78 48 96 25; 67 103 7 95 2 35; 20 120 16 56 44 77 对应概率: 0.311	0.370	0.249 0.070
% N-5: 取4类 72 62 49 80 30; 96 64 16 35 52; 5 109 24 117 10; 58 116 61 84 93 对应概率: 0.409 0.058 0.273 0.260
% N-7: 取4类 11 30 77 113 84 48 18; 78 4 60 22 73 45 74; 4 11 74 28 92 69 119; 119 11 116 73 95 110 10 对应概率: 0.357 0.151 0.147 0.345
% N-4: 取4类 115 82 59 41; 94 62 74 82; 23 18 7 74; 16 70 35 11 对应概率: 0.298 0.479 0.181 0.042
% N-8: 取4类 46 30 61 117 55 115 6 64; 76 102 24 94 64 60 65 37; 10 120 4 80 49 42 30 34; 74 75 37 100 21 1 26 62 对应概率: 0.104 0.289 0.369 0.238 

% N-3: 取4类 32 91 48; 9 121 113; 9 93 58; 7 114 122 对应概率: 0.449 0.265 0.132 0.154
% N-9: 取4类 1 115 39 42 67 41 61 120 20; 64 74 22 9 113 80 85 66 57; 69 43 7 2 110 52 82 109 119; 97 66 55 2 38 32 47 27 78 对应概率: 0.122 0.361 0.329 0.188
% N-10: 取4类 30 116 26 64 84 9 61 8 66 86; 8 1 37 29 55 32 122 96 102 10; 40 121 67 2 102 70 100 90 12 45; 29 119 85 37 23 47 92 27 77 45 对应概率: 0.262 0.491 0.100 0.147
% N-2: 取4类 2 24; 44 61; 74 62; 74 61 对应概率: 0.579 0.294 0.029 0.098
% N-11: 取4类 82 47 84 37 77 43 106 45 78 86 23; 11 50 88 101 49 82 51 25 117 47 103; 1 12 51 28 113 44 57 31 66 59 110; 122 80 15 99 87 84 65 44 40 10 24 对应概率: 0.085 0.510 0.165 0.240
T1 = S1(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T1, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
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
[cluster_center,proportion,cluster_idx] = kmeans_lables(T2, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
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
[cluster_center,proportion,cluster_idx] = kmeans_lables(T3, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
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
[cluster_center,proportion,cluster_idx] = kmeans_lables(T4, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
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
[cluster_center,proportion,cluster_idx] = kmeans_lables(T5, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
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

T6 = S6(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T6, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T6(idx,:);                % 该类样本值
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
            
        fprintf('  具体故障情况:%d\n',Result6(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

T7 = S7(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T7, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T7(idx,:);                % 该类样本值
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
            
        fprintf('  具体故障情况:%d\n',Result7(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

T8 = S8(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T8, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T8(idx,:);                % 该类样本值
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
            
        fprintf('  具体故障情况:%d\n',Result8(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

T9 = S9(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T9, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T9(idx,:);                % 该类样本值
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
            
        fprintf('  具体故障情况:%d\n',Result9(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end

T10 = T10(:,1);
[cluster_center,proportion,cluster_idx] = kmeans_lables(T10, 4);
    fprintf('\n===== K-means 聚类结果 =====\n');
    for i = 1:4
        u = cluster_center(i,:);             % 每个聚类的均值
        idx = find(cluster_idx == i);      % 该类样本索引
        num = size(idx,1);                 % 记录每一类的样本数
        vals = T10(idx,:);                % 该类样本值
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
            
        fprintf('  具体故障情况:%d\n',Result10(nearest_pos,:))
        fprintf('  故障情况所占概率:%.3f\n',proportion(i));
    end
