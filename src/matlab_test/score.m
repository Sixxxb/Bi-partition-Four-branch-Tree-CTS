
% 模拟多种情况
num_samples = 1000; % 模拟100种情况
num_indicators = 3; % 3个指标

% 存储模拟数据
ranks = randi(15, num_samples, num_indicators); % 每个样本随机分配1到15的排名
scores = zeros(num_samples, num_indicators);
weights = ones(num_samples, 1);

% 计算每种情况的分数和权重
for i = 1:num_samples
    for j = 1:num_indicators
        % 获取基础分
        scores(i, j) = rank_to_score(ranks(i, j));
    end
    
    % 计算权重调整
    top_5_count = sum(ranks(i, :) <= 5);
    below_10_count = sum(ranks(i, :) > 10);
    
    if top_5_count > 1
        weights(i) = weights(i) * (1.1 ^ (top_5_count - 1));
    end
    if below_10_count > 0
        weights(i) = weights(i) * (0.9 ^ below_10_count);
    end
end

% 计算最终加权分数
final_scores = sum(scores, 2) .* weights;

% 将结果存储在表格中
T = table(ranks, scores, weights, final_scores, ...
    'VariableNames', {'Rankings', 'Scores', 'Weights', 'FinalScore'});

% 将表格展示给用户
disp('模拟数据：');
disp(T);

% 可视化分析
figure;
subplot(2,1,1);
histogram(final_scores, 'BinWidth', 5);
title('加权总分分布');
xlabel('加权总分');
ylabel('频率');

subplot(2,1,2);
plot(sort(final_scores, 'descend'), 'o-');
title('加权总分降序排列');
xlabel('样本编号');
ylabel('加权总分');

% 显示最划算的排名组合（前rank名）
rank=20;
[sorted_scores, idx] = sort(final_scores, 'descend');
best_rankings = ranks(idx(1:rank), :);
best_scores = scores(idx(1:rank), :);
best_weights = weights(idx(1:rank), :);
best_final_scores = sorted_scores(1:rank);

% 输出最划算的前10种组合
best_table = table(best_rankings, best_scores, best_weights, best_final_scores, ...
    'VariableNames', {'Rankings', 'Scores', 'Weights', 'FinalScore'});

fprintf('最划算的前%d种排名组合：',rank);
disp(best_table);

% 定义排名得分函数
function score = rank_to_score(rank)
    if rank == 1
        score = 10;
    elseif rank == 2
        score = 9;
    elseif rank == 3
        score = 8;
    elseif rank == 4
        score = 7;
    elseif rank == 5
        score = 6;
    elseif rank >= 6 && rank <= 8
        score = 4;
    elseif rank >= 9 && rank <= 10
        score = 3;
    else
        score = 1;
    end
end

