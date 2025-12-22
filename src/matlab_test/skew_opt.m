% MATLAB 脚本：多层次缓冲器插入并连接时钟源

% 清理环境
clear;
clc;

%% 1. 定义版图区域
% 版图区域的四个顶角坐标 [(x_min, y_min), (x_max, y_max)]
diearea = [0, 0;    % (x_min, y_min)
           0, 1000; % (x_min, y_max)
           1000, 1000; % (x_max, y_max)
           1000, 0];    % (x_max, y_min)

x_min = diearea(1,1);
y_min = diearea(1,2);
x_max = diearea(3,1);
y_max = diearea(3,2);

%% 2. 生成随机叶节点
num_leaf_nodes = 65;
rng('default'); % 设置随机种子以便复现
leaf_x = x_min + (x_max - x_min) * rand(num_leaf_nodes, 1);
leaf_y = y_min + (y_max - y_min) * rand(num_leaf_nodes, 1);
leaf_positions = [leaf_x, leaf_y];

% 为每个叶节点命名，例如 'LEAF1', 'LEAF2', ..., 'LEAF65'
leaf_names = arrayfun(@(i) sprintf('LEAF%d', i), 1:num_leaf_nodes, 'UniformOutput', false);

% 创建一个表格存储节点信息
nodes = table();
nodes.Name = leaf_names';
nodes.X = leaf_x;
nodes.Y = leaf_y;
nodes.Type = repmat({'LEAF'}, num_leaf_nodes, 1);

%% 3. 初始化图结构
% 初始化一个空的无向图
G = graph();

% 添加叶节点到图中
G = addnode(G, table(nodes.Name, nodes.X, nodes.Y, nodes.Type));

%% 4. 多层次缓冲器插入
% 定义时钟源的位置 (可以设定为版图中心或其他位置)
CLK_pos = [(x_min + x_max)/2, (y_min + y_max)/2];

% 定义网格划分级别列表
grid_levels = [16, 4, 1];

% 初始化缓冲器索引
% 找到现有的缓冲器节点，假设缓冲器命名为 'BUF1', 'BUF2', ...
existing_buf_indices = arrayfun(@(i) any(strcmp(nodes.Name, sprintf('BUF%d', i))), 1:100, 'UniformOutput', false);
existing_buf_indices = find([existing_buf_indices{:}]);
buf_index = max(existing_buf_indices) + 1;
if isempty(buf_index)
    buf_index = 1;
end

% 当前层的节点名称（初始为叶节点）
current_level_nodes = nodes.Name;
optimize_buf_nodes = [];



% 进行多层次缓冲器插入
for grid_size = grid_levels
    [grid_width, grid_height] = calculate_grid_size(x_min, x_max, y_min, y_max, grid_size);
    grid = assign_nodes_to_grid(current_level_nodes, nodes, x_min, y_min, grid_width, grid_height);
    next_level_nodes = {};
    
    keys = grid.keys;
    for i = 1:length(keys)
        group = grid(keys{i});
        % 获取组内节点的位置
        subgroup_positions = nodes(strcmp(nodes.Name, group), {'X', 'Y'});
        positions = [subgroup_positions.X, subgroup_positions.Y];
        % 计算组中心
        group_center = calculate_center(positions);
        
        % 创建缓冲器节点名称
        buf_name = sprintf('BUF%d', buf_index);
        buf_index = buf_index + 1;
        
        % 添加缓冲器节点到节点表格
        new_node = table({buf_name}, group_center(1), group_center(2), {'BUF'}, 'VariableNames', {'Name', 'X', 'Y', 'Type'});
        nodes = [nodes; new_node];
        
        % 添加缓冲器节点到图中
        G = addnode(G, table(new_node.Name, new_node.X, new_node.Y, new_node.Type));
        
        % 连接缓冲器节点与组内节点
        for j = 1:length(group)
            G = addedge(G, buf_name, group{j});
        end
        
        % 将缓冲器节点添加到下一层
        next_level_nodes{end+1} = buf_name; %#ok<SAGROW>
        optimize_buf_nodes{end+1} = buf_name; %#ok<SAGROW>
    end
    
    % 更新当前层的节点为缓冲器节点
    current_level_nodes = next_level_nodes;
end

%% 5. 连接时钟源
% 添加时钟源节点到节点表格
clk_name = 'CLK';
nodes = [nodes; table({clk_name}, CLK_pos(1), CLK_pos(2), {'CLK'}, 'VariableNames', {'Name', 'X', 'Y', 'Type'})];

% 添加时钟源节点到图中
G = addnode(G, table(clk_name, CLK_pos(1), CLK_pos(2), 'CLK', 'VariableNames', {'Name', 'X', 'Y', 'Type'}));

% 连接时钟源到最后一层的缓冲器节点
if ~isempty(current_level_nodes)
    % 假设连接到所有最后一层的缓冲器节点
    for i = 1:length(current_level_nodes)
        G = addedge(G, clk_name, current_level_nodes{i});
    end
    fprintf('已将时钟源 CLK 连接到缓冲器节点：%s\n', strjoin(current_level_nodes, ', '));
else
    % 如果没有缓冲器节点，直接连接到叶节点
    for i = 1:length(current_level_nodes)
        G = addedge(G, clk_name, current_level_nodes{i});
    end
    fprintf('已将时钟源 CLK 直接连接到叶节点：%s\n', strjoin(current_level_nodes, ', '));
end

% 将时钟源添加到优化缓冲器节点列表
optimize_buf_nodes{end+1} = clk_name;

%% 6. 缓冲器位置优化（可选）
% 由于 initial_buffer_optimize 未定义，这里暂时留空或实现简单优化
% 例如，可以对缓冲器节点的位置进行微调以进一步平衡时钟树

% 示例：简单移动缓冲器节点到其连接节点的几何中心
% 仅作为占位符
for i = 1:length(optimize_buf_nodes)
    node = optimize_buf_nodes{i};
    node_type = nodes.Type(strcmp(nodes.Name, node));
    if strcmp(node_type{1}, 'BUF')
        % 获取连接到此缓冲器的所有子节点
        neighbors = neighbors(G, node);
        if ~isempty(neighbors)
            neighbor_positions = [nodes.X(strcmp(nodes.Name, neighbors.Name)), nodes.Y(strcmp(nodes.Name, neighbors.Name))];
            new_center = calculate_center(neighbor_positions);
            % 更新缓冲器节点的位置
            nodes.X(strcmp(nodes.Name, node)) = new_center(1);
            nodes.Y(strcmp(nodes.Name, node)) = new_center(2);
        end
    end
end

%% 7. 更新图中节点的位置属性
% MATLAB 的 graph 对象不直接支持节点属性更新，
% 因此我们需要重新创建图的边并保留节点位置
% 这里假设节点名称唯一，可以使用 name-based indexing

% 提取所有边
edge_table = G.Edges;

% 重建图以更新节点位置
G = graph(edge_table.EndNodes(:,1), edge_table.EndNodes(:,2));

%% 8. 可视化结果
figure;
hold on;
grid on;
axis equal;
title('时钟树结构');

% 绘制所有节点
for i = 1:height(nodes)
    node = nodes(i,:);
    if strcmp(node.Type{1}, 'LEAF')
        plot(node.X, node.Y, 'ro', 'MarkerSize', 6, 'DisplayName', '叶节点');
    elseif strcmp(node.Type{1}, 'BUF')
        plot(node.X, node.Y, 'bs', 'MarkerSize', 6, 'DisplayName', '缓冲器节点');
    elseif strcmp(node.Type{1}, 'CLK')
        plot(node.X, node.Y, 'kp', 'MarkerSize', 10, 'DisplayName', '时钟源 CLK');
    end
end

% 绘制所有边
for i = 1:size(edge_table,1)
    src = edge_table.EndNodes{i,1};
    tgt = edge_table.EndNodes{i,2};
    src_pos = [nodes.X(strcmp(nodes.Name, src)), nodes.Y(strcmp(nodes.Name, src))];
    tgt_pos = [nodes.X(strcmp(nodes.Name, tgt)), nodes.Y(strcmp(nodes.Name, tgt))];
    plot([src_pos(1), tgt_pos(1)], [src_pos(2), tgt_pos(2)], 'k-');
end

% 添加图例
% MATLAB 会自动重复图例条目，因此我们需要自定义图例
% 只添加一次每种类型
plot(xlim, ylim, 'w') % 创建空对象以避免重复图例条目
legend({'叶节点', '缓冲器节点', '时钟源 CLK'}, 'Location', 'best');

xlabel('X 坐标');
ylabel('Y 坐标');
hold off;

%% 9. 显示缓冲器连接信息
fprintf('\n缓冲器节点及其连接的子节点：\n');
for i = 1:length(optimize_buf_nodes)
    node = optimize_buf_nodes{i};
    connected_nodes = neighbors(G, node).Name;
    fprintf('%s 连接到: %s\n', node, strjoin(connected_nodes, ', '));
end
% 定义辅助函数：计算网格尺寸
function [grid_width, grid_height] = calculate_grid_size(x_min, x_max, y_min, y_max, n)
    grid_width = (x_max - x_min) / sqrt(n);
    grid_height = (y_max - y_min) / sqrt(n);
end

% 定义辅助函数：将节点分配到网格中
function grid = assign_nodes_to_grid(current_level_nodes, nodes_table, x_min, y_min, grid_width, grid_height)
    grid = containers.Map('KeyType', 'char', 'ValueType', 'any');
    for i = 1:length(current_level_nodes)
        node = current_level_nodes{i};
        node_info = nodes_table(strcmp(nodes_table.Name, node), :);
        x = node_info.X;
        y = node_info.Y;
        grid_x = floor((x - x_min) / grid_width);
        grid_y = floor((y - y_min) / grid_height);
        key = sprintf('%d_%d', grid_x, grid_y);
        if ~isKey(grid, key)
            grid(key) = {};
        end
        grid(key){end+1} = node;
    end
end

% 定义辅助函数：计算节点组的中心位置
function center = calculate_center(positions)
    center_x = mean(positions(:,1));
    center_y = mean(positions(:,2));
    center = [center_x, center_y];
end