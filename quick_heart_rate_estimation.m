%% ===== 【新增】快速心率估计 =====
function hr_bpm = quick_heart_rate_estimation(signal, fs)
    % 快速估计心率
    
    % 简单方法：使用自相关
    signal = signal - mean(signal);
    
    % 带通滤波
    [b, a] = butter(2, [0.5, 40]/(fs/2));
    signal_filt = filtfilt(b, a, signal);
    
    % 自相关
    max_lag = round(fs * 2);  % 最多2秒
    [corr_seq, lags] = xcorr(signal_filt, max_lag, 'coeff');
    lags = lags / fs;  % 转换为秒
    
    % 寻找第一个正峰（排除零点）
    positive_lags = lags(lags > 0.2);  % 排除太小的时间差
    corr_seq_pos = corr_seq(lags > 0.2);
    
    [pks, locs] = findpeaks(corr_seq_pos, 'MinPeakHeight', 0.3);
    
    if ~isempty(pks)
        % 选择第一个显著峰
        hr_period = positive_lags(locs(1));  % 周期（秒）
        hr_bpm = 60 / hr_period;
    else
        hr_bpm = 0;
    end
end
