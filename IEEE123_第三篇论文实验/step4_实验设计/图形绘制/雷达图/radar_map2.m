
clc;
clear;
close all;

%% 1. 输入原始数据

data = [
    0.3573  0.6413  0       1.7207;
    0.8856  0.9002  2.0558  2.4427;
    0.8578  0.8716  1.4663  2.0770;
    0.9359  0.9308  3.0818  3.3705
];

% 指标名称
labels = {'\itr_{load}', '\itR_{ps}', '\itX', '\itob'};

% 图例名称
groupNames = {'case1','case2','case3','case4'};

% 各维度的最小值和最大值
rMin = [0.20  0.50  0.00  0.00];
rMax = [1.00  1.00  3.10  3.40];

% 网格层数
nGrid = 5;

% 数据组数和指标数量
[nGroup,nDim] = size(data);

%% 2. 设置绘图颜色

% 四组数据的颜色
colors = [
    0.337  0.420  0.620;   % 深蓝色（保留）
    0.678  0.553  0.733;   % 淡紫色（保留）
    0.851  0.620  0.678;   % 淡粉色（新增）
    0.541  0.549  0.749    % 灰紫色（新增）
];

% 圆形网格颜色
gridColor = [0.800 0.600 0.610];

% 径向坐标轴颜色
axisColor = [0.600 0.595 0.750];

% 刻度文字颜色
tickColor = [0.680 0.350 0.380];

% 外边界颜色
borderColor = [0.72 0.72 0.76];

% 数据标记样式
markers = {'o','s','^','d'};

%% 3. 对绘图坐标进行归一化

% 检查数据是否超过设定范围
if any(any(data < rMin)) || any(any(data > rMax))
    error('原始数据超出设定的坐标轴范围，请调整rMin或rMax。');
end

% 将各个维度独立映射至[0,1]
data_norm = (data-rMin)./(rMax-rMin);

% 从顶部开始，按照顺时针方向排列
theta = pi/2-(0:nDim-1)*2*pi/nDim;

% 用于绘制圆形网格
theta_circle = linspace(0,2*pi,360);

%% 4. 创建画布

figure('Color','w', ...
       'Position',[300 100 850 680]);

ax = axes('Position',[0.09 0.10 0.72 0.84]);

hold(ax,'on');
axis(ax,'equal');
axis(ax,'off');

xlim(ax,[-1.50 1.50]);
ylim(ax,[-1.35 1.35]);

set(ax,'FontName','Times New Roman');

%% 5. 绘制浅色圆形背景

patch(ax,cos(theta_circle),sin(theta_circle), ...
    [0.97 0.97 0.98], ...
    'EdgeColor','none', ...
    'FaceAlpha',0.65);

%% 6. 绘制同心圆虚线网格

for k = 1:nGrid

    r = k/nGrid;

    plot(ax,r*cos(theta_circle), ...
            r*sin(theta_circle), ...
            '--', ...
            'Color',gridColor, ...
            'LineWidth',1.1);

end

% 绘制最外层圆形边界
plot(ax,cos(theta_circle),sin(theta_circle), ...
    '-', ...
    'Color',borderColor, ...
    'LineWidth',0.8);

%% 7. 绘制径向坐标轴

for j = 1:nDim

    plot(ax,[0 cos(theta(j))], ...
            [0 sin(theta(j))], ...
            '-', ...
            'Color',axisColor, ...
            'LineWidth',1.5);

end

%% 8. 绘制四组数据的填充区域

hPatch = gobjects(nGroup,1);

for g = 1:nGroup

    r = data_norm(g,:);

    % 极坐标转化为直角坐标
    x = r.*cos(theta);
    y = r.*sin(theta);

    % 闭合多边形
    x = [x x(1)];
    y = [y y(1)];

    % 绘制半透明区域
    hPatch(g) = patch(ax,x,y,colors(g,:), ...
        'FaceAlpha',0.18, ...
        'EdgeColor',colors(g,:), ...
        'LineWidth',2.0);

end

%% 9. 绘制数据轮廓和数据标记

for g = 1:nGroup

    r = data_norm(g,:);

    x = r.*cos(theta);
    y = r.*sin(theta);

    % 绘制闭合轮廓线
    plot(ax,[x x(1)],[y y(1)], ...
        '-', ...
        'Color',colors(g,:), ...
        'LineWidth',2.3);

    % 绘制数据标记
    plot(ax,x,y, ...
        'LineStyle','none', ...
        'Marker',markers{g}, ...
        'MarkerSize',6.5, ...
        'MarkerFaceColor',colors(g,:), ...
        'MarkerEdgeColor','w', ...
        'LineWidth',0.8);

end

%% 10. 为各个维度添加独立数值刻度

for j = 1:nDim

    % 当前维度的真实数值刻度
    tickValues = linspace(rMin(j),rMax(j),nGrid+1);

    for k = 1:nGrid

        % 当前刻度在圆形网格中的位置
        r = k/nGrid;

        tx = r*cos(theta(j));
        ty = r*sin(theta(j));

        % 针对不同坐标轴调整刻度文字位置
        switch j

            case 1  % 顶部坐标轴
                tx = tx+0.035;
                ha = 'left';
                va = 'middle';

            case 2  % 右侧坐标轴
                ty = ty+0.035;
                ha = 'center';
                va = 'bottom';

            case 3  % 底部坐标轴
                tx = tx-0.035;
                ha = 'right';
                va = 'middle';

            case 4  % 左侧坐标轴
                ty = ty-0.035;
                ha = 'center';
                va = 'top';

        end

        % 显示原始数值
        text(ax,tx,ty, ...
            sprintf('%.2f',tickValues(k+1)), ...
            'FontName','Times New Roman', ...
            'FontSize',10, ...
            'Color',tickColor, ...
            'HorizontalAlignment',ha, ...
            'VerticalAlignment',va);

    end

end

%% 11. 添加指标名称及边界范围

labelR = 1.09;

for j = 1:nDim

    tx = labelR*cos(theta(j));
    ty = labelR*sin(theta(j));

    switch j

        case 1
            ha = 'center';
            va = 'bottom';

        case 2
            ha = 'left';
            va = 'middle';

        case 3
            ha = 'center';
            va = 'top';

        case 4
            ha = 'right';
            va = 'middle';

    end

    % 指标名称及其边界范围
    labelText = {
        labels{j};
        sprintf('[%.2f, %.2f]',rMin(j),rMax(j))
    };

    text(ax,tx,ty,labelText, ...
        'FontName','Times New Roman', ...
        'FontSize',14, ...
        'Color',[0.15 0.15 0.18], ...
        'HorizontalAlignment',ha, ...
        'VerticalAlignment',va, ...
        'Interpreter','tex');

end

%% 12. 标记雷达图中心

plot(ax,0,0,'o', ...
    'MarkerSize',3, ...
    'MarkerFaceColor',axisColor, ...
    'MarkerEdgeColor','none');

%% 13. 添加图例

lgd = legend(ax,hPatch,groupNames, ...
    'FontName','Times New Roman', ...
    'FontSize',12, ...
    'Box','on', ...
    'Color','w', ...
    'EdgeColor',[0.75 0.75 0.75]);

% 调整图例位置及高度，以容纳四组数据
set(lgd,'Units','normalized', ...
        'Position',[0.80 0.12 0.15 0.18]);

%% 14. 导出高清图片

set(gcf,'InvertHardcopy','off');

% 导出600 DPI高清PNG图片
print(gcf,'Radar_Comparison_4Groups','-dpng','-r600');

% 导出EPS矢量图片（如有需要）
% print(gcf,'Radar_Comparison_4Groups','-depsc','-painters');

% 导出PDF图片（如有需要）
% exportgraphics(gcf,'Radar_Comparison_4Groups.pdf', ...
%     'ContentType','vector');
