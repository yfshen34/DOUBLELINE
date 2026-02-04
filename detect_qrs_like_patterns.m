function has_qrs = detect_qrs_like_patterns(signal, fs)
    % 简单检测是否有QRS样模式
    
    N = length(signal);
    if N < fs  % 至少1秒数据
        has_qrs = false;
        return;
    end
    
    % 1. 归一化信号
    signal_norm = (signal - mean(signal)) / std(signal);
    
    % 2. 检测高峰值（可能的R峰）
    % QRS通常有高于3倍标准差的峰值
    high_peaks = find(abs(signal_norm) > 3);
    
    if length(high_peaks) < 3  % 至少3个高峰
        has_qrs = false;
        return;
    end
    
    % 3. 检查峰值间隔是否合理（对应心率40-300 bpm）
    peak_intervals = diff(high_peaks) / fs;  % 转换为秒
    valid_intervals = peak_intervals(peak_intervals > 0.2 & peak_intervals < 1.5);
    
    if length(valid_intervals) < 2
        has_qrs = false;
        return;
    end
    
    % 4. 检查间隔的一致性
    interval_std = std(valid_intervals);
    interval_mean = mean(valid_intervals);
    
    % 如果间隔相对标准差小于50%，认为有规律性
    has_qrs = (interval_std / interval_mean) < 0.5;
end
