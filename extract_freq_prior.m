%% ===== 【新增】提取频域先验 =====
function prior = extract_freq_prior(channel_info)
    % 从各通道分析结果中提取综合先验信息
    
    n_channels = length(channel_info);
    
    prior = struct();
    prior.has_strong_maternal = false;
    prior.has_strong_fetal = false;
    prior.best_maternal_ch = 0;
    prior.best_fetal_ch = 0;
    prior.maternal_confidence = 0;
    prior.fetal_confidence = 0;
    prior.estimated_maternal_hr = 0;
    prior.estimated_fetal_hr = 0;
    
    % 收集所有检测结果
    maternal_candidates = [];
    fetal_candidates = [];
    
    for ch = 1:n_channels
        info = channel_info{ch};
        
        if info.has_comb
            hr_bpm = info.hr_bpm;
            
            % 根据心率范围分类
            if hr_bpm >= 50 && hr_bpm <= 100
                % 母心范围
                maternal_candidates = [maternal_candidates; ...
                    [ch, info.confidence, hr_bpm]];
            elseif hr_bpm >= 110 && hr_bpm <= 160
                % 胎心范围
                fetal_candidates = [fetal_candidates; ...
                    [ch, info.confidence, hr_bpm]];
            end
        end
    end
    
    % 选择最佳母心通道
    if ~isempty(maternal_candidates)
        [~, idx] = max(maternal_candidates(:, 2));  % 按置信度
        best = maternal_candidates(idx, :);
        
        prior.has_strong_maternal = true;
        prior.best_maternal_ch = best(1);
        prior.maternal_confidence = best(2);
        prior.estimated_maternal_hr = best(3);
    end
    
    % 选择最佳胎心通道
    if ~isempty(fetal_candidates)
        [~, idx] = max(fetal_candidates(:, 2));  % 按置信度
        best = fetal_candidates(idx, :);
        
        prior.has_strong_fetal = true;
        prior.best_fetal_ch = best(1);
        prior.fetal_confidence = best(2);
        prior.estimated_fetal_hr = best(3);
    end
    
    % 输出总结
    if prior.has_strong_maternal
        fprintf('  频域先验: 母心估计%.0f bpm (通道%d, 置信度%.2f)\n', ...
            prior.estimated_maternal_hr, prior.best_maternal_ch, prior.maternal_confidence);
    end
    
    if prior.has_strong_fetal
        fprintf('  频域先验: 胎心估计%.0f bpm (通道%d, 置信度%.2f)\n', ...
            prior.estimated_fetal_hr, prior.best_fetal_ch, prior.fetal_confidence);
    end
end
