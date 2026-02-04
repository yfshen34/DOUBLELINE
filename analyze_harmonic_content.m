function harmonic_structure = analyze_harmonic_content(signal, fs)
    % 分析信号的谐波结构
    
    N = length(signal);
    harmonic_structure = struct();
    harmonic_structure.main_freq = NaN;
    harmonic_structure.num_harmonics = 0;
    harmonic_structure.harmonic_ratio = 0;
    harmonic_structure.quality_score = 0;
    
    if N < fs
        return;
    end
    
    % 频谱分析
    [psd, freq] = pwelch(signal, hamming(min(N, fs*2)), ...
                         floor(min(N, fs*2)/2), [], fs);
    
    % 限制到合理范围
    max_freq = 20;
    idx = freq <= max_freq;
    freq = freq(idx);
    psd = psd(idx);
    
    % 归一化
    psd_norm = psd / max(psd);
    
    % 寻找峰值
    [peak_vals, peak_locs] = findpeaks(psd_norm, ...
        'MinPeakHeight', 0.1, ...
        'MinPeakDistance', round(0.3/(freq(2)-freq(1))));
    
    if isempty(peak_locs)
        return;
    end
    
    peak_freqs = freq(peak_locs);
    
    % 寻找可能的基频
    candidate_f0s = peak_freqs(peak_freqs >= 0.5 & peak_freqs <= 5);
    
    if isempty(candidate_f0s)
        return;
    end
    
    % 尝试每个候选基频
    best_score = 0;
    best_f0 = NaN;
    best_harmonics = 0;
    
    for i = 1:length(candidate_f0s)
        f0 = candidate_f0s(i);
        
        % 检查谐波
        harmonics_found = 0;
        for h = 2:4
            expected_freq = f0 * h;
            
            % 在预期频率附近寻找峰值
            tolerance = min(0.1 * expected_freq, 0.3);
            matches = find(abs(peak_freqs - expected_freq) < tolerance);
            
            if ~isempty(matches)
                harmonics_found = harmonics_found + 1;
            end
        end
        
        % 计算谐波分数
        harmonic_score = harmonics_found / 3;  % 最多3个谐波
        
        if harmonic_score > best_score
            best_score = harmonic_score;
            best_f0 = f0;
            best_harmonics = harmonics_found;
        end
    end
    
    harmonic_structure.main_freq = best_f0;
    harmonic_structure.num_harmonics = best_harmonics;
    harmonic_structure.harmonic_ratio = best_score;
    
    % 质量评分
    if ~isnan(best_f0)
        % 基于谐波数量和基频合理性
        freq_score = 1 - abs(best_f0 - 1.2)/5;  % 1.2Hz为中心
        harmonic_structure.quality_score = 0.7 * best_score + 0.3 * freq_score;
    end
end