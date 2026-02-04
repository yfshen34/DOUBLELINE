%% ===== 【新增】快速梳状波检测 =====
function info = quick_comb_detection(pxx, f, fs)
    % 快速检测频谱中的梳状波模式
    % 返回结构体包含检测结果
    
    info = struct();
    info.has_comb = false;
    info.best_f0 = 0;
    info.confidence = 0;
    info.hr_bpm = 0;
    
    % 寻找显著峰值
    [pks, locs] = findpeaks(pxx, 'MinPeakProminence', max(pxx)*0.05);
    peak_freqs = f(locs);
    
    if length(pks) < 3
        return;
    end
    
    % 限制在合理的心率范围 (0.5-5 Hz, 30-300 bpm)
    valid_mask = (peak_freqs >= 0.5) & (peak_freqs <= 5);
    peak_freqs = peak_freqs(valid_mask);
    pks = pks(valid_mask);
    
    if length(pks) < 2
        return;
    end
    
    % 寻找可能的基频间隔
    % 使用简单的峰间间隔统计
    intervals = [];
    for i = 1:length(peak_freqs)-1
        for j = i+1:length(peak_freqs)
            interval = abs(peak_freqs(j) - peak_freqs(i));
            if interval > 0.3 && interval < 3  % 合理的心率间隔
                intervals = [intervals; interval];
            end
        end
    end
    
    if isempty(intervals)
        return;
    end
    
    % 找到最常见的间隔
    [counts, centers] = hist(intervals, 20);
    [~, max_idx] = max(counts);
    candidate_f0 = centers(max_idx);
    
    % 简单验证：检查是否有谐波
    tolerance = candidate_f0 * 0.2;
    harmonic_count = 0;
    
    for h = 1:min(3, floor(5/candidate_f0))
        expected = candidate_f0 * h;
        if any(abs(peak_freqs - expected) < tolerance)
            harmonic_count = harmonic_count + 1;
        end
    end
    
    if harmonic_count >= 2  % 至少一个基频+一个谐波
        info.has_comb = true;
        info.best_f0 = candidate_f0;
        info.confidence = harmonic_count / 3;
        info.hr_bpm = candidate_f0 * 60;
    end
end



