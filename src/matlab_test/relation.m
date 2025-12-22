%% 考虑max_rc约束
clear
clc
r = 0.00854572;
c = 1.47624e-07;
% netrc_max = 44.6569;
netrc_max = 446.569;

% buf_delay=42;
buf_delay=25.6901;

die_w=1434327;
die_h=1353139;

clk_x=0;
clk_y=676569;

Die_MD_max=(die_w-clk_x)+(die_h-clk_y);

k = 0.69 * 1/2 * r * c;
D_max = sqrt((2 * netrc_max) / (r * c));
fprintf("版图尺寸( %d , %d )\n",die_w,die_h)
fprintf("时钟源距离最大值：%d\n",Die_MD_max);
fprintf("约束条件下距离最大值：%d\n",round(D_max));

% Die_MD_max=1356824+798132;

% 定义 D 和 N 的范围
D_values = linspace(0, Die_MD_max, 10000);  % D 从 0 到 D_max
N_values = 0:1:40;                  % N 从 1 到 20

% 初始化延迟矩阵
latency1 = zeros(length(D_values), length(N_values));
latency2 = zeros(length(D_values), length(N_values));


% 计算每个 D 和 N 组合的 latency1 和 latency2
for i = 1:length(D_values)
    D = D_values(i);
    for j = 1:length(N_values)
        N = N_values(j);
        
        % 计算 latency1
        latency1(i, j) = k * D^2;
        
        % 计算 latency2
        D_i = D / N; % 假设 D 的均匀分布
        if D_i <= D_max
            latency2(i, j) = (N - 1) * buf_delay + N*k * D_i^2;
        else
            latency2(i, j) = NaN; % 如果 D_i > D_max，则不可行
        end
    end
end

% 绘制 latency1
figure;
mesh(N_values, D_values, latency1);
xlabel('N');
ylabel('D');
zlabel('Latency 1');
title('Latency 1 关于 D 和 N 的函数');

% 绘制 latency2
figure;
% hold on
mesh(N_values, D_values, latency2);
xlabel('N');
ylabel('D');
zlabel('Latency 2');
title('Latency 2 关于 D 和 N 的函数');

%% 不考虑max_rc约束
r = 0.00854572;
c = 1.47624e-07;
netrc_max = 44.6569;

k = 0.69 * 1/2 * r * c;
D_max = sqrt((2 * netrc_max) / (r * c));

Die_MD_max=1356824+798132;

% 定义 D 和 N 的范围
D_values = linspace(0, Die_MD_max, 10000);  % D 从 0 到 D_max
N_values = 1:1:20;                  % N 从 1 到 20

% 初始化延迟矩阵
latency1 = zeros(length(D_values), length(N_values));
latency2 = zeros(length(D_values), length(N_values));

% 计算每个 D 和 N 组合的 latency1 和 latency2
for i = 1:length(D_values)
    D = D_values(i);
    for j = 1:length(N_values)
        N = N_values(j);
        
        % 计算 latency1
        latency1(i, j) = k * D^2;
        
        % 计算 latency2
        D_i = D / N; % 假设 D 的均匀分布
        
        latency2(i, j) = (N - 1) * 42 + N*k * D_i^2;
    end
end


% 绘制 latency1
figure;
mesh(N_values, D_values, latency1);
xlabel('N');
ylabel('D');
zlabel('Latency 1');
title('Latency 1 关于 D 和 N 的函数');

% 绘制 latency2
figure;
% hold on
mesh(N_values, D_values, latency2);
xlabel('N');
ylabel('D');
zlabel('Latency 2');
title('Latency 2 关于 D 和 N 的函数');
%% 
%% 考虑max_rc约束
clear
clc
r = 0.00854572;
c = 1.47624e-07;
netrc_max = 446.569;

buf_delay = 25.6901;

die_w = 1434327;
die_h = 1353139;

clk_x = 0;
clk_y = 676569;

Die_MD_max = (die_w - clk_x) + (die_h - clk_y);

k = 0.69 * 1/2 * r * c;
D_max = sqrt((2 * netrc_max) / (r * c));
disp(k)
fprintf("版图尺寸( %d , %d )\n", die_w, die_h)
fprintf("时钟源距离最大值：%d\n", Die_MD_max);
fprintf("约束条件下距离最大值：%d\n", round(D_max));

% 定义 D 和 N 的范围
D_values = linspace(0, Die_MD_max, 1000);  % D 从 0 到 Die_MD_max
N_values = 0:1:40;                         % N 从 0 到 40

% 初始化延迟矩阵
latency1 = zeros(length(D_values), length(N_values));
latency2 = zeros(length(D_values), length(N_values));

% 计算每个 D 和 N 组合的 latency1 和 latency2
for i = 1:length(D_values)
    D = D_values(i);
    for j = 1:length(N_values)
        N = N_values(j);
        
        % 计算 latency1
        latency1(i, j) = k * D^2;
        
        % 计算 latency2
        D_i = D / (N+1);
%         if D_i <= D_max
            latency2(i, j) = N * buf_delay + (N+1) * k * D_i^2;
%         else
%             latency2(i, j) = NaN; % 如果 D_i > D_max，则不可行
%         end
    end
end

% 绘制 latency1 的三维图
% figure;
% mesh(N_values, D_values, latency1);
% xlabel('N');
% ylabel('D');
% zlabel('Latency 1');
% title('Latency 1 关于 D 和 N 的函数');

% 绘制 latency2 的三维图
figure;
mesh(N_values, D_values, latency2);
xlabel('N');
ylabel('D');
zlabel('Latency 2');
title('Latency 2 关于 D 和 N 的函数');
hold on;

% 找到每个 D 值下 latency2 最小的 N
[min_latency, min_N_index] = min(latency2, [], 2);
optimal_N = N_values(min_N_index);

% 提取有效的 D 和最优 N 值
valid_indices = ~isnan(min_latency);
optimal_D = D_values(valid_indices);
optimal_N = optimal_N(valid_indices);
optimal_latency = min_latency(valid_indices);

% 绘制最小值曲线
% plot3(optimal_N, optimal_D, optimal_latency, 'r', 'LineWidth', 2);

% 在三维图中标记出最小值曲线点
% scatter3(optimal_N, optimal_D, optimal_latency, 'filled', 'r');
% legend('Latency 2', 'Optimal Path', 'Optimal Points');
% hold off;

% 绘制最小值曲线的二维图
figure;
plot(optimal_D, optimal_N, 'b', 'LineWidth', 2);
xlabel('D');
ylabel('Optimal N');
title('Optimal N 关于 D 的函数');

%% 考虑max_rc约束 画出分段函数 画出曼哈顿矩形
clear
clc

% 参数设置
r = 0.00854572;
c = 1.47624e-07;
netrc_max = 446.569;
buf_delay = 25.6901;
die_w = 1661763;
die_h = 977508;
clk_x = 0;
clk_y = 802177;

% 计算最大距离约束
Die_MD_max = (die_w - clk_x) + (die_h - clk_y);
k = 0.69 * 1/2 * r * c;
D_max = sqrt((2 * netrc_max) / (r * c));
fprintf("版图尺寸( %d , %d )\n", die_w, die_h)
fprintf("时钟源距离最大值：%d\n", Die_MD_max);
fprintf("约束条件下距离最大值：%d\n", round(D_max));

% 定义 D 和 N 的范围
D_values = linspace(0, Die_MD_max, Die_MD_max + 1);  % D 从 0 到 Die_MD_max
N_values = 0:1:40;                                  % N 从 0 到 40

% 初始化延迟矩阵
latency1 = zeros(length(D_values), length(N_values));
latency2 = zeros(length(D_values), length(N_values));

% 计算每个 D 和 N 组合的 latency1 和 latency2
for i = 1:length(D_values)
    D = D_values(i);
    for j = 1:length(N_values)
        N = N_values(j);
        
        % 计算 latency1
        latency1(i, j) = k * D^2;
        
        % 计算 latency2
        D_i = D / (N + 1);
        if D_i <= D_max
            latency2(i, j) = N * buf_delay + (N + 1) * k * D_i^2;
        else
            latency2(i, j) = NaN; % 如果 D_i > D_max，则不可行
        end
    end
end

% 找到每个 D 值下 latency2 最小的 N
[min_latency, min_N_index] = min(latency2, [], 2);
optimal_N = N_values(min_N_index);

% 提取有效的 D 和最优 N 值
valid_indices = ~isnan(min_latency);
optimal_D = D_values(valid_indices);
optimal_N = optimal_N(valid_indices);
optimal_latency = min_latency(valid_indices);

% 绘制最小值曲线的二维图
figure;
plot(optimal_D, optimal_N, 'b', 'LineWidth', 2);
xlabel('D');
ylabel('Optimal N');
title('Optimal N 关于 D 的函数');

% 提取每个最优N的区间范围
N_values_unique = unique(optimal_N, 'stable'); % 按顺序获取唯一的N值
D_segments = zeros(length(N_values_unique), 2); % 存储每个N的对应D区间

% 遍历每个唯一的N，找到对应的D区间
for i = 1:length(N_values_unique)
    N_curr = N_values_unique(i);
    D_curr = optimal_D(optimal_N == N_curr); % 提取当前N对应的所有D值
    
    % 记录每个N对应的D的起始和结束区间
    D_segments(i, 1) = min(D_curr); % 起始D值
    D_segments(i, 2) = max(D_curr); % 结束D值
end

% 打印分段函数
fprintf('\nOptimal N 关于 D 的分段函数为：\n');
for i = 1:length(N_values_unique)
    fprintf('N(D)=%d,D∈[%d, %d]\n', N_values_unique(i), D_segments(i, 1), D_segments(i, 2));
end


% 绘制版图区域和版图中心
figure;
hold on
ctr_x=die_w/2;
ctr_y=die_h/2;

% 绘制版图区域和时钟源
rectangle('Position', [0, 0, die_w, die_h], 'EdgeColor', 'k', 'LineWidth', 2); % 绘制版图
plot(ctr_x, ctr_y, 'ro', 'MarkerSize', 3, 'LineWidth', 2); % 标记时钟源点
text(ctr_x + 50000, ctr_y, 'die center', 'Color', 'r', 'FontSize', 12);

% 为每个唯一的N绘制最大D值的曼哈顿矩形（菱形）
colors = lines(length(N_values_unique)); % 生成颜色数组
for i = 1:length( N_values_unique(1:2) )
    N_curr = N_values_unique(i);
    D_max_curr = D_segments(i, 2); % 对应该N的最大D值

    % 计算菱形的四个顶点
    vertices_x = [ctr_x, ctr_x + D_max_curr, ctr_x, ctr_x - D_max_curr, ctr_x];
    vertices_y = [ctr_y + D_max_curr, ctr_y, ctr_y - D_max_curr, ctr_y, ctr_y + D_max_curr];

    % 绘制曼哈顿菱形
%   fill(vertices_x, vertices_y, colors(i, :), 'FaceAlpha', 0.1, 'EdgeColor', colors(i, :), ...
%        'LineWidth', 1.5, 'LineStyle', '--');
    plot(vertices_x, vertices_y)

end

% 设置图形属性
xlabel('X (um)');
ylabel('Y (um)');
title('版图区域及不同N值对应的曼哈顿菱形');
axis equal; % 保持纵横比一致
xlim([0, die_w]);
ylim([0, die_h]);
grid on;
hold off;
