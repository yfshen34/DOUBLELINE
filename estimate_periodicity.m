
function periodicity_score = estimate_periodicity(signal, fs)
    % 估计信号周期性得分 (0-1)
    
    N = length(signal);
    if N < fs * 3  % 至少3秒数据
        periodicity_score = 0;
        return;
    end
    
    % 归一化信号
    signal_norm = (signal - mean(signal)) / std(signal);
    
    % 计算自相关
    max_lag = round(fs * 1.5);  % 最多1.5秒延迟
    [autocorr_seq, lags] = xcorr(signal_norm, max_lag, 'coeff');
    
    % 取正延迟部分
    autocorr_seq = autocorr_seq(lags >= 0);
    lags = lags(lags >= 0);
    
    % 寻找周期性峰值（排除零延迟）
    if length(autocorr_seq) > round(fs*0.3)
        % 跳过前300ms（避免QRS自身相关）
        search_range = autocorr_seq(round(fs*0.3):end);
        
        % 寻找峰值
        try
            [peaks, peak_locs] = findpeaks(search_range, ...
                'MinPeakHeight', 0.2, ...
                'MinPeakProminence', 0.1);
            
            if isempty(peaks)
                periodicity_score = 0;
                return;
            end
            
            % 调整索引
            peak_locs = peak_locs + round(fs*0.3) - 1;
            
            % 计算周期性得分
            % 基于：1) 峰值高度 2) 峰值数量 3) 间隔一致性
            avg_peak_height = mean(peaks);
            
            if length(peaks) > 1
                % 计算间隔一致性
                peak_times = lags(peak_locs) / fs;
                intervals = diff(peak_times);
                interval_cv = std(intervals) / mean(intervals);  % 变异系数
                consistency = 1 - min(interval_cv, 1);  % 0-1，1表示完全一致
                
                % 综合得分
                periodicity_score = 0.5 * avg_peak_height + 0.5 * consistency;
            else
                periodicity_score = 0.3 * avg_peak_height;  % 只有一个峰值
            end
            
        catch
            periodicity_score = 0;
        end
    else
        periodicity_score = 0;
    end
    
    % 确保在0-1范围内
    periodicity_score = max(0, min(1, periodicity_score));
end