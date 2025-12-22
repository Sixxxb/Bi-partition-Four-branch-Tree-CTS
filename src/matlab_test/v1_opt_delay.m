%% 这个程序用于探究BUF插入对不同长度路径的影响
clear
clc
r = 0.00854572;
c = 1.47624e-07;
% netrc_max = 446.569;
netrc_max = 201.848;
netrc_max = 10;
buf_delay = 25.6901;
ff_count = 138733;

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
        if D_i <= D_max
            latency2(i, j) = N * buf_delay + (N+1) * k * D_i^2;
        else
            latency2(i, j) = NaN; % 如果 D_i > D_max，则不可行
        end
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
%% 
clc
n_values=0:1:6;
skew_max = zeros(length(n_values),1);
buf_count = zeros(length(n_values),1);
grid_count = zeros(length(n_values),1);
for i=1:length(n_values)
    grid_count(i)=4^n_values(i);
    skew_max(i) = 0.5 * k * ( (die_w+die_h) / sqrt(grid_count(i)) )^2;
    grid_width = die_w / sqrt(grid_count(i));
    grid_height = die_h / sqrt(grid_count(i));
    fprintf("网格数量%d, 网格长宽(%.2f, %.2f), skew_max = %.3f\n", ...
        grid_count(i), grid_width, grid_height, skew_max(i))
    buf_count(i) = 0;
    for j=0:n_values(i)
        buf_count(i) = buf_count(i) + 4^j;
    end
    fprintf("构建X树需要BUF: %d\n", buf_count(i));
end

figure;
plot(n_values, skew_max, LineWidth=2)
xlabel('X树层数');
ylabel('skew_{max}');
title('skew上界和X树层数关系');

figure;
plot(n_values, buf_count, LineWidth=2)
xlabel('X树层数');
ylabel('BUF数量');
title('BUF数量和X树层数关系');


%% 

% 北太天元画图党的二十大精神
%（蓝色信纸，撒满随机分布的星星、二十大精神部分语句、红心)

clc
clf
close all
clear all

% load_plugin("time");
axis equal;
axis([-12 7 -12 3]);
fill([-12 -12 7 7], [-12 3 3 -12], [0.5843 0.8157 0.9882]);
hold on
pause(1)

axis equal;
axis([-12 7 -12 3]);
x = rand(50, 1);
y = rand(50, 1);
x = -12 + x * 19;
y = -12 + y * 15;

%金黄色的星星
scatter(x, y, 800, 'p', 'filled', 'MarkerFaceColor', [255/255, 233/255, 0])
pause(1)
text(-12, 2, '党的二十精神', 'Color', 'red', 'FontSize', 30)

%画一个红心
pause(1)
t = linspace(-2.9, 2.9, 1000);
X = 16 .* (sin(t)) .^ 3;
Y = 13 .* cos(t) - 5 .* cos(2 .* t) - 2 .* cos(3 .* t) - cos(4 .* t);
fill(X / 13, Y / 13 + 2, [180, 39, 45] ./ 255, 'EdgeColor', [180, 39, 45] ./ 255, 'LineWidth', 2)
hold on

hold on
pause(1)
text(-12, -1, '一、坚持党的领导，建设中国特色', 'Color', 'red', 'FontSize', 30)
text(-12, -2, '   社会主义先进文明', 'Color', 'red', 'FontSize', 30)
pause(0.3)
text(-12, -3, '二、实行科学发展观，推动经济社会', 'Color', 'red', 'FontSize', 30)
text(-12, -4, '    发展进入现代化新阶段', 'Color', 'red', 'FontSize', 30)

pause(0.4)
x = -10:1:5;
y = -5 * ones(size(x));
n = length(x);

for k = 1:1:n
    scatter(x(1:k), y(1:k), 500, 'o', 'filled', 'MarkerFaceColor', [1, 0, 0])
    pause(0.2)
end

pause(0.4)
text(-12, -6, '六、维护世界和平，推动构建人类', 'Color', 'red', 'FontSize', 30)
text(-12, -7, '     命运共同体。', 'Color', 'red', 'FontSize', 30)
pause(0.5)
x = -10:1:5;
y = -8 * ones(size(x));
n = length(x);

for k = 1:1:n
    scatter(x(1:k), y(1:k), 500, 'o', 'filled', 'MarkerFaceColor', [1, 0, 0])
    pause(0.2)
end

pause(1)
text(-12, -10, '北太天元数值计算通用软件绘制   ', 'Color', 'red', 'FontSize', 30)
hold off
% unload_plugin("time");



