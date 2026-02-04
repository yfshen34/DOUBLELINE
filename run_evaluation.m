% offset=10000.0;
% qrsAf=0;
qrsAf=qrsAf(qrsAf >= 9950);
qrsF_all_global=qrsF;
fs=1000;
% qrsAf=qrsF_cf;
% qrsF_all_global=qrsF_f;
% qrsF = qrsF_f;

tolerance=0.05*fs;

[Sen, PPV, F1, TP, FP, FN] = evaluate_qrs_performance(qrsAf, qrsF_all_global, fs);

% recall = calculateRecallRate(qrsAf, qrsF_all_global, tolerance);
% precision = calculatePrecision(qrsAf, qrsF_all_global, tolerance);
plotSignalComparisonSamples(qrsAf, qrsF, fs, PPV, Sen);

fprintf('=== 综合评估结果 ===\n');
fprintf('敏感度(Sen):   %.1f%% (关注漏检)\n', Sen*100);
fprintf('阳性预测值(PPV): %.1f%% (关注误报)\n', PPV*100);
fprintf('F1分数:       %.3f (综合平衡指标)\n', F1);



% plotSignalComparisonClose(qrsAf_sec, qrsF_sec, precision, recall);
% 
%  text(4.2, 1.9, sprintf('召回率: %.1f%%', recall), ...
%         'FontSize', 12, 'FontWeight', 'bold', ...
%         'BackgroundColor', [1 1 1 0.7], 'EdgeColor', 'k');
%  hold off;



function matched_pairs = find_matches(true_samples, detected_samples, fs, match_window_sec)
% 查找匹配的QRS对
match_window_samples = round(match_window_sec * fs);
matched_pairs = [];
matched_detected = false(size(detected_samples));

for i = 1:length(true_samples)
    true_sample = true_samples(i);
    diffs = abs(detected_samples - true_sample);
    
    % 找到最近的检测
    [min_diff, min_idx] = min(diffs);
    
    if min_diff <= match_window_samples && ~matched_detected(min_idx)
        matched_pairs = [matched_pairs; i, min_idx];
        matched_detected(min_idx) = true;
    end
end
end

% function plotSignalComparisonClose(PFP_times, APFP_times)
%     % 创建图形窗口
%     figure('Color', 'white', 'Position', [100, 100, 800, 500]);
% 
%     % 设置轴范围和标签
%     xlim([0 65]);
%     ylim([0 2]);
%     xlabel('时间 (秒)');
%     title('信号位置对比图');
%     set(gca, 'YTick', [0.5 1.2], 'YTickLabel', {'qrsF all', 'qrsAf'});
%     grid on;
%     hold on;
% 
%     % 绘制PFP数据 (蓝色竖线，在上部)
%     for i = 1:length(PFP_times)
%         x = PFP_times(i);
%         line([x x], [1.55 0.85], 'Color', [0 0.4470 0.7410], 'LineWidth', 1.5);
%     end
% 
%     % 绘制APFP数据 (橙色竖线，在下部)
%     for i = 1:length(APFP_times)
%         x = APFP_times(i);
%         line([x x], [0.15 0.85], 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1.5);
%     end
% 
%     % 添加黑色标记（示例位置）
%     plot(0.2, 1.2, 'k_', 'MarkerSize', 10, 'LineWidth', 2); % PFP标记
%     plot(0.2, 0.5, 'k_', 'MarkerSize', 10, 'LineWidth', 2); % APFP标记
% 
%     % 添加参考线
%     plot([0 5], [1.2 1.2], 'k--', 'LineWidth', 0.5); % PFP参考线
%     plot([0 5], [0.5 0.5], 'k--', 'LineWidth', 0.5); % APFP参考线
% 
% end

function recall = calculateRecallRate(ref_times, detected_times, tolerance)

    % 初始化匹配计数器
    true_positives = 0;
    
    % 遍历所有参考信号
    for i = 1:length(ref_times)
        ref_time = ref_times(i);
        
        % 检查是否有检测信号在容差范围内
        diffs = abs(detected_times - ref_time);
        if any(diffs <= tolerance)
            true_positives = true_positives + 1;
        end
    end
    
    % 计算召回率
    recall = (true_positives / length(ref_times)) * 100;
    
    % 显示结果
    fprintf('召回率计算结果:\n');
    fprintf('参考信号总数: %d\n', length(ref_times));
    fprintf('正确识别的信号数: %d\n', true_positives);
    fprintf('召回率: %.2f%%\n', recall);
end

function precision = calculatePrecision(ref_times, detected_times, tolerance)
    % 初始化计数器
    true_positives = 0;
    false_positives = 0;
    
    % 遍历所有检测信号
    for i = 1:length(detected_times)
        detected_time = detected_times(i);
        
        % 检查是否有参考信号在容差范围内
        diffs = abs(ref_times - detected_time);
        if any(diffs <= tolerance)
            true_positives = true_positives + 1;
        else
            false_positives = false_positives + 1;
        end
    end
    
    % 计算精确率
    precision = (true_positives / (true_positives + false_positives)) * 100;
    
    % 显示结果
    fprintf('精确率计算结果:\n');
    fprintf('检测信号总数: %d\n', length(detected_times));
    fprintf('正确检测的信号数: %d\n', true_positives);
    fprintf('误检信号数: %d\n', false_positives);
    fprintf('精确率: %.2f%%\n', precision);
end

function [Sen, PPV, F1, TP, FP, FN] = evaluate_qrs_performance(true_samples, detected_samples, fs)
% 统一的评估函数，返回所有指标
    
    tolerance_samples = round(0.05 * fs);  % 50ms容差
    
    % 计算匹配
    TP = 0; FN = 0; FP = 0;
    matched_detected = false(size(detected_samples));
    
    % 为每个真实QRS找匹配
    for i = 1:length(true_samples)
        true_pos = true_samples(i);
        diffs = abs(detected_samples - true_pos);
        [min_diff, min_idx] = min(diffs);
        
        if min_diff <= tolerance_samples && ~matched_detected(min_idx)
            TP = TP + 1;
            matched_detected(min_idx) = true;
        else
            FN = FN + 1;
        end
    end
    
    % 假阳性 = 未匹配的检测
    FP = sum(~matched_detected);
    
    % 计算指标
    Sen = safe_divide(TP, TP + FN);      % 召回率/敏感度
    PPV = safe_divide(TP, TP + FP);     % 精确率/阳性预测值
    if (Sen + PPV) > 0
        F1 = 2 * Sen * PPV / (Sen + PPV); % F1分数
    else
        F1 = 0;
    end
    
    % 输出结果
    fprintf('\n=== QRS检测性能评估 ===\n');
    fprintf('真实QRS数: %d\n', length(true_samples));
    fprintf('检测QRS数: %d\n', length(detected_samples));
    fprintf('真阳性(TP): %d\n', TP);
    fprintf('假阴性(FN): %d\n', FN);
    fprintf('假阳性(FP): %d\n', FP);
    fprintf('敏感度/召回率(Sen/Recall): %.2f%%\n', Sen*100);
    fprintf('阳性预测值/精确率(PPV/Precision): %.2f%%\n', PPV*100);
    fprintf('F1分数: %.3f\n', F1);
end

function result = safe_divide(numerator, denominator)
    if denominator > 0
        result = numerator / denominator;
    else
        result = 0;
    end
end

 function plotSignalComparisonSamples(true_samples, detected_samples, fs, PPV, Sen)
% 使用采样点绘图的信号对比函数
% true_samples: 真实QRS采样点
% detected_samples: 检测到的QRS采样点
% fs: 采样率
% precision, recall: 评估指标

% 转换为秒用于绘图
true_sec = true_samples / fs;
detected_sec = detected_samples / fs;

% 创建图形窗口
figure('Color', 'white', 'Position', [100, 100, 900, 600]);

% 设置轴范围和标签
xlim([0 65]);
ylim([0 2]);
xlabel('时间 (秒)');
ylabel('信号位置');
title(sprintf('QRS检测对比图 (fs=%dHz)', fs));
set(gca, 'YTick', [0.5 1.2], 'YTickLabel', {'检测结果', '真实标注'}, ...
    'FontSize', 11, 'GridLineStyle', ':', 'GridAlpha', 0.3);
grid on;
hold on;

% 绘制真实QRS（蓝色竖线，在上部）
for i = 1:length(true_sec)
    x = true_sec(i);
    line([x x], [1.55 0.85], 'Color', [0 0.4470 0.7410], ...
        'LineWidth', 2, 'LineStyle', '-');
end

% 绘制检测到的QRS（红色竖线，在下部）
for i = 1:length(detected_sec)
    x = detected_sec(i);
    line([x x], [0.15 0.85], 'Color', [0.8500 0.3250 0.0980], ...
        'LineWidth', 1.5, 'LineStyle', '-');
end

% 添加匹配标记（绿线连接匹配的QRS）
match_window_sec = 0.05;  % 50ms
matched_pairs = find_matches(true_samples, detected_samples, fs, match_window_sec);

for i = 1:size(matched_pairs, 1)
    true_x = true_sec(matched_pairs(i, 1));
    detected_x = detected_sec(matched_pairs(i, 2));
    plot([detected_x, true_x], [0.85, 0.85], 'g-', 'LineWidth', 1);
    plot(true_x, 0.85, 'go', 'MarkerSize', 6, 'MarkerFaceColor', 'g');
end

% 添加图例和统计信息
legend_handles = [
    plot(NaN, NaN, 'b-', 'LineWidth', 2, 'DisplayName', '真实QRS'),
    plot(NaN, NaN, 'r-', 'LineWidth', 1.5, 'DisplayName', '检测QRS'),
    plot(NaN, NaN, 'g-o', 'LineWidth', 1, 'MarkerSize', 6, 'DisplayName', '匹配对')
];
legend(legend_handles, 'Location', 'northeast', 'FontSize', 10);

% 添加统计信息框
stats_text = sprintf(['统计信息:\n' ...
                     '真实QRS数: %d\n' ...
                     '检测QRS数: %d\n' ...
                     '匹配数(TP): %d\n' ...
                     'Sen(关注漏检）: %.1f%%\n' ...
                     'PPV（关注精确）: %.1f%%'], ...
    length(true_samples), length(detected_samples), ...
    size(matched_pairs, 1), Sen*100, PPV*100);

annotation('textbox', [0.78, 0.75, 0.18, 0.18], ...
    'String', stats_text, ...
    'FontSize', 10, ...
    'BackgroundColor', [1 1 1 0.9], ...
    'EdgeColor', 'k', ...
    'LineWidth', 1);

hold off;
end