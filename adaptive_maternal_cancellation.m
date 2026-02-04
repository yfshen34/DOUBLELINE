function Xr1 = adaptive_maternal_cancellation(X, maternal_source, ~, fs, maternal_features)
    % 频域自适应的母心抵消
    
    % 提取母心的频域特征
    f0 = maternal_features.harmonic_analysis.best_f0;
    harmonic_freqs = [];
    
    % 估计母心的主要频率成分
    if ~isnan(f0)
        for h = 1:5
            harmonic_freqs = [harmonic_freqs, f0 * h];
        end
    end
    
    % 频域滤波：在母心频率处创建陷波
    [b, a] = butter(4, [f0-0.2, f0+0.2]/(fs/2), 'stop');
    X_filtered = filtfilt(b, a, X);
    
    % 对谐波频率也进行陷波
    for h = 2:3
        harmonic_freq = f0 * h;
        if harmonic_freq < fs/2
            [bh, ah] = butter(4, [harmonic_freq-0.3, harmonic_freq+0.3]/(fs/2), 'stop');
            X_filtered = filtfilt(bh, ah, X_filtered);
        end
    end
    
    % 时域抵消的残差
    Xr1_time = X - maternal_source * pinv(maternal_source) * X;
    
    % 结合频域和时域抵消的结果
    alpha = 0.7;  % 时域抵消权重
    Xr1 = alpha * Xr1_time + (1-alpha) * X_filtered;
    
    fprintf('自适应母心抵消完成 (陷波频率: %.1f Hz + 谐波)\n', f0);
end
