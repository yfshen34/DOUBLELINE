% 在预处理后调用评估函数
function [X_processed, assessment] = adaptive_preprocessing(ECG_off, fs)
    % 自适应预处理
    
    fprintf('\n=== 自适应预处理 ===\n');
    
    % 尝试不同的预处理强度
    strategies = {
        'minimal',      % 仅工频去除
        'light',        % 工频去除 + 轻度去趋势
        'standard',     % 标准预处理
        'aggressive'    % 强预处理
    };
    
    best_score = -inf;
    best_result = [];
    best_assessment = [];
    best_strategy = '';
    
    for i = 1:length(strategies)
        strategy = strategies{i};
        
        try
            % 应用预处理策略
            X_proc = apply_preprocessing_strategy(ECG_off, fs, strategy);
            
            % 评估预处理质量（使用第一个通道）
            [is_ok, assessment] = assess_preprocessing_quality(...
                ECG_off(:, 1), X_proc(:, 1), fs);
            
            % 计算综合得分
            score = calculate_preprocessing_score(assessment);
            
            fprintf('策略 "%s": 得分=%.2f, 可接受=%s\n', ...
                strategy, score, string(is_ok));
            
            if score > best_score && is_ok
                best_score = score;
                best_result = X_proc;
                best_assessment = assessment;
                best_strategy = strategy;
            end
            
        catch ME
            fprintf('策略 "%s" 失败: %s\n', strategy, ME.message);
        end
    end
    
    if ~isempty(best_result)
        fprintf('\n✅ 选择策略: "%s" (得分=%.2f)\n', best_strategy, best_score);
        fprintf('%s\n', best_assessment.recommendation);
        X_processed = best_result;
    else
        fprintf('\n⚠ 所有策略都不可接受，使用原始信号\n');
        X_processed = ECG_off;
        assessment = struct('recommendation', '使用原始信号');
    end
end

function score = calculate_preprocessing_score(assessment)
    % 计算预处理综合得分
    % 越高越好
    
    % 基础分
    base_score = 100;
    
    % 惩罚项
    snr_penalty = max(0, -assessment.snr_change_db) * 5;  % 每dB SNR下降扣5分
    energy_penalty = assessment.ecg_energy_loss_pct * 0.5;  % 每1%能量损失扣0.5分
    qrs_penalty = (100 - assessment.qrs_preservation_pct) * 0.3;  % QRS保留不足
    hr_penalty = assessment.hr_error_pct * 2;  % 每1%心率误差扣2分
    
    score = base_score - snr_penalty - energy_penalty - qrs_penalty - hr_penalty;
end