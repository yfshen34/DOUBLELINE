%% ===== 辅助函数：谐波评分 =====
function harmonic_score = compute_harmonic_score(pxx, f, fundamental_freq)
    % 计算谐波结构评分
    % 心电信号通常在基频的倍数处有谐波
    
    if fundamental_freq <= 0 || fundamental_freq > 10  % 最大心率600bpm=10Hz
        harmonic_score = 0;
        return;
    end
    
    % 检查前3个谐波
    n_harmonics = min(3, floor(f(end) / fundamental_freq));
    
    if n_harmonics < 2
        harmonic_score = 0.5;  % 至少有一个基频
        return;
    end
    
    harmonic_peaks = zeros(1, n_harmonics);
    
    for h = 1:n_harmonics
        freq_target = fundamental_freq * h;
        % 在目标频率附近寻找峰值
        freq_range = [max(0.1, freq_target - 0.5), freq_target + 0.5];
        idx_range = find(f >= freq_range(1) & f <= freq_range(2));
        
        if ~isempty(idx_range)
            [peak_val, ~] = max(pxx(idx_range));
            harmonic_peaks(h) = peak_val;
        end
    end
    
    % 谐波衰减通常是指数型的
    if harmonic_peaks(1) > 0
        decay_ratio = harmonic_peaks(2) / harmonic_peaks(1);
        if decay_ratio > 0.1 && decay_ratio < 1.0
            harmonic_score = 0.5 + 0.5 * decay_ratio;
        else
            harmonic_score = 0.5;
        end
    else
        harmonic_score = 0.3;
    end
end