% 基于case8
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


% 设置缓冲器初始坐标
buf1_x = 0;
buf1_y = 0;
buf2_x = 500000;
buf2_y = 500000;

% 计算曼哈顿距离
D_manhattan = abs(buf1_x - buf2_x) + abs(buf1_y - buf2_y);

% 输出曼哈顿距离
fprintf("两个缓冲器的曼哈顿距离为：%d\n", D_manhattan);

% 通过插入1个BUF计算最优延迟
N = 1;
D = D_manhattan;  % 使用计算的曼哈顿距离
latency2_optimal = NaN;

if D <= Die_MD_max
    D_i = D / (N + 1);
    if D_i <= D_max
        latency2_optimal = N * buf_delay + (N + 1) * k * D_i^2;
    end
end

fprintf("插入1个BUF时的最优延迟为：%.4f\n", latency2_optimal);

% 绘制 BUF 位置与延迟的三维图
x_values = linspace(0, 500000, 100);  % 在0到500000之间移动BUF
y_values = linspace(0, 500000, 100);  % y轴上假设的移动范围
latency_map = zeros(length(x_values), length(y_values));

for i = 1:length(x_values)
    for j = 1:length(y_values)
        D_new_1 = abs(buf1_x - x_values(i)) + abs(buf1_y - y_values(j));
        D_new_2 = abs(buf2_x - x_values(i)) + abs(buf2_y - y_values(j));
        disp(D_new_2 + D_new_1)
        latency_map(j, i) = k * (D_new_1^2 + D_new_2^2) + buf_delay;  % 超过版图最大距离

    end

end

% 绘制三维图像
figure;
mesh(x_values, y_values, latency_map);
xlabel('X 坐标');
ylabel('Y 坐标');
zlabel('延迟');
title('BUF位置与延迟的关系');
