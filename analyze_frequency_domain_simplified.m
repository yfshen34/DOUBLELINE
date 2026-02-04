function features = analyze_frequency_domain_simplified(signal, fs, varargin)
    % 针对胎儿心电信号的简化频域分析
    % 专门检测谐波一致性和循环周期性
    
    % 参数解析
    p = inputParser;
    addParameter(p, 'debug', false, @islogical);
    parse(p, varargin{:});
    debug_mode = p.Results.debug;
    
    N = length(signal);
    
    % 初始化特征结构
    features = struct();
    features.is_likely_ecg = false;
    features.ecg_quality_score = 0;
    features.estimated_type = 'unknown';
    
    %% ===== 1. 信号质量检查 =====
    if N < fs  % 至少1秒数据
        if debug_mode
            fprintf('信号太短 (%d 采样点)\n', N);
        end
        return;
    end
    
    if std(signal) < eps
        if debug_mode
            fprintf('信号方差为0\n');
        end
        return;
    end
    
    %% ===== 2. 信号预处理 =====
    % 去趋势
    signal_detrended = detrend(signal);
    
    % 标准化
    signal_norm = signal_detrended / std(signal_detrended);
    
    % 可选：轻微滤波保留心电频段
    [b, a] = butter(4, [0.5, 40]/(fs/2), 'bandpass');
    signal_filtered = filtfilt(b, a, signal_norm);
    
    %% ===== 3. 频谱分析 =====
    % 使用合适的窗长
    window_length = min(round(fs * 2), N/2);  % 2秒窗
    noverlap = floor(window_length / 2);
    nfft = 2^nextpow2(window_length * 2);
    
    [psd, freq] = pwelch(signal_filtered, hamming(window_length), ...
                         noverlap, nfft, fs);
    
    % 聚焦于心电相关频率 (0-20 Hz)
    idx_ecg = freq <= 20;
    freq_ecg = freq(idx_ecg);
    psd_ecg = psd(idx_ecg);
    
    % 归一化频谱
    psd_norm = psd_ecg / max(psd_ecg);
    
    %% ===== 4. 谱熵计算 =====
    psd_normalized = psd_ecg / (sum(psd_ecg) + eps);
    spectral_entropy = -sum(psd_normalized .* log(psd_normalized + eps));
    
    % 归一化到0-1范围
    max_possible_entropy = log(length(psd_normalized));
    normalized_entropy = spectral_entropy / max_possible_entropy;
    
    features.spectral_entropy = normalized_entropy;
    
    %% ===== 5. 谐波一致性检测 (α, 2α, 3α) =====
    % 寻找显著峰值
    [peak_values, peak_locs] = findpeaks(psd_norm, ...
        'MinPeakHeight', 0.1, ...
        'MinPeakDistance', round(0.3/(freq_ecg(2)-freq_ecg(1))), ...  % 0.3Hz间隔
        'MinPeakProminence', 0.05);
    
    peak_freqs = freq_ecg(peak_locs);
    
    if debug_mode
        fprintf('找到 %d 个显著峰值: ', length(peak_freqs));
        for i = 1:min(3, length(peak_freqs))
            fprintf('%.2fHz ', peak_freqs(i));
        end
        fprintf('\n');
    end
    
    % 谐波分析
    harmonic_results = analyze_harmonics(peak_freqs, peak_values, debug_mode);
    
    features.harmonic_analysis.best_f0 = harmonic_results.best_f0;
    features.harmonic_analysis.harmonic_score = harmonic_results.score;
    features.harmonic_analysis.num_harmonics = harmonic_results.num_harmonics;
    features.harmonic_analysis.confidence = harmonic_results.confidence;
    
    %% ===== 6. 循环周期性检测 (f 和 f-α) =====
    cyclic_results = analyze_cyclic_periodicity(signal_filtered, fs, debug_mode);
    
    features.cyclic_analysis.cyclic_score = cyclic_results.score;
    features.cyclic_analysis.best_alpha = cyclic_results.best_alpha;
    features.cyclic_analysis.confidence = cyclic_results.confidence;
    
    %% ===== 7. 心电特异性频带分析 =====
    % 定义心电相关频带
    maternal_low = 0.67;  % 40 bpm
    maternal_high = 3.0;  % 180 bpm
    fetal_low = 1.67;     % 100 bpm
    fetal_high = 5.0;     % 300 bpm
    
    maternal_energy = sum(psd_ecg(freq_ecg >= maternal_low & freq_ecg <= maternal_high));
    fetal_energy = sum(psd_ecg(freq_ecg >= fetal_low & freq_ecg <= fetal_high));
    total_energy = sum(psd_ecg);
    
    features.maternal_energy_ratio = maternal_energy / (total_energy + eps);
    features.fetal_energy_ratio = fetal_energy / (total_energy + eps);
    
    % 主要能量频带
    [~, max_idx] = max(psd_ecg);
    features.dominant_frequency = freq_ecg(max_idx);
    
    %% ===== 8. 综合判断是否为心电信号 =====
    % 使用多特征融合
    ecg_score = 0;
    
    if ~isnan(harmonic_results.best_f0)
        % 特征1: 基础频率合理 (0.5-5 Hz)
        if harmonic_results.best_f0 >= 0.5 && harmonic_results.best_f0 <= 5.0
            freq_score = 1 - abs(harmonic_results.best_f0 - 1.5) / 4.5;  % 1.5Hz为中心
            ecg_score = ecg_score + 0.3 * freq_score;
        end
    end
    
    % 特征2: 谐波一致性
    ecg_score = ecg_score + 0.3 * harmonic_results.score;
    
    % 特征3: 循环周期性
    ecg_score = ecg_score + 0.2 * cyclic_results.score;
    
    % 特征4: 谱熵不太高（不是白噪声）
    entropy_score = max(0, 1 - normalized_entropy);
    ecg_score = ecg_score + 0.1 * entropy_score;
    
    % 特征5: 能量集中于心电频带
    ecg_energy_score = max(features.maternal_energy_ratio, features.fetal_energy_ratio);
    ecg_score = ecg_score + 0.1 * ecg_energy_score;
    
    features.ecg_quality_score = min(1, ecg_score);
    
    %% ===== 9. 信号类型分类 =====
    if ecg_score > 0.4  % 阈值
        features.is_likely_ecg = true;
        
        if ~isnan(harmonic_results.best_f0)
            % 根据基础频率和能量分布分类
            if harmonic_results.best_f0 < 1.2 && features.maternal_energy_ratio > 0.3
                features.estimated_type = 'maternal';
            elseif harmonic_results.best_f0 >= 1.5 && features.fetal_energy_ratio > 0.2
                features.estimated_type = 'fetal';
            else
                features.estimated_type = 'ecg_unknown';
            end
        else
            features.estimated_type = 'ecg_unknown';
        end
    else
        features.is_likely_ecg = false;
        
        if normalized_entropy > 0.85
            features.estimated_type = 'noise';
        else
            features.estimated_type = 'unknown';
        end
    end
    
    %% ===== 10. 调试输出 =====
    if debug_mode
        fprintf('频域分析结果:\n');
        fprintf('  谱熵: %.3f\n', normalized_entropy);
        fprintf('  基础频率: %.2f Hz (%.0f bpm)\n', ...
            harmonic_results.best_f0, harmonic_results.best_f0*60);
        fprintf('  谐波分数: %.3f (%d个谐波)\n', ...
            harmonic_results.score, harmonic_results.num_harmonics);
        fprintf('  循环分数: %.3f (α=%.3f Hz)\n', ...
            cyclic_results.score, cyclic_results.best_alpha);
        fprintf('  母心能量比: %.3f, 胎心能量比: %.3f\n', ...
            features.maternal_energy_ratio, features.fetal_energy_ratio);
        fprintf('  心电质量分: %.3f\n', ecg_score);
        fprintf('  判断结果: %s\n', features.estimated_type);
        fprintf('  是否为心电信号: %s\n\n', ...
            string(features.is_likely_ecg));
    end
end

%% ===== 辅助函数1: 谐波分析 =====
function results = analyze_harmonics(peak_freqs, peak_values, debug_mode)
    results.best_f0 = NaN;
    results.score = 0;
    results.num_harmonics = 0;
    results.confidence = 0;
    
    if length(peak_freqs) < 2
        return;
    end
    
    best_score = 0;
    best_f0 = NaN;
    best_harmonics = [];
    
    % 尝试每个峰值作为基础频率
    for i = 1:length(peak_freqs)
        f0_candidate = peak_freqs(i);
        
        % 寻找谐波
        harmonics_found = 0;
        harmonic_freqs = [];
        harmonic_ratios = [];
        
        for h = 2:4  % 检查2次、3次、4次谐波
            expected_freq = f0_candidate * h;
            
            % 在预期频率附近寻找峰值
            freq_tolerance = min(0.1 * expected_freq, 0.3);  % 10%或0.3Hz
            matches = find(abs(peak_freqs - expected_freq) < freq_tolerance);
            
            if ~isempty(matches)
                harmonics_found = harmonics_found + 1;
                harmonic_freqs = [harmonic_freqs; peak_freqs(matches(1))];
                harmonic_ratios = [harmonic_ratios; ...
                    peak_values(matches(1)) / peak_values(i)];
            end
        end
        
        % 计算谐波分数
        if harmonics_found >= 1
            % 分数1: 谐波数量
            score1 = harmonics_found / 3;  % 最多3个谐波
            
            % 分数2: 谐波幅度规律性（通常递减）
            if length(harmonic_ratios) > 1
                ratio_diff = diff(harmonic_ratios);
                score2 = mean(ratio_diff < 0);  % 是否递减
            else
                score2 = 0.5;  % 单个谐波，中性分数
            end
            
            % 分数3: 谐波频率准确性
            freq_errors = [];
            for h = 1:length(harmonic_freqs)
                expected = f0_candidate * (h+1);
                actual = harmonic_freqs(h);
                freq_errors = [freq_errors; abs(expected - actual)];
            end
            score3 = 1 - mean(freq_errors) / (f0_candidate * 0.5);  % 50%容差
            
            total_score = 0.5*score1 + 0.3*score2 + 0.2*score3;
            
            if total_score > best_score
                best_score = total_score;
                best_f0 = f0_candidate;
                best_harmonics = harmonics_found;
            end
        end
    end
    
    results.best_f0 = best_f0;
    results.score = best_score;
    results.num_harmonics = best_harmonics;
    results.confidence = best_score;
    
    if debug_mode && ~isnan(best_f0)
        fprintf('  谐波分析: f0=%.2fHz, 分数=%.3f, %d个谐波\n', ...
            best_f0, best_score, best_harmonics);
    end
end

%% ===== 辅助函数2: 循环周期性分析 =====
function results = analyze_cyclic_periodicity(signal, fs, debug_mode)
    results.score = 0;
    results.best_alpha = NaN;
    results.confidence = 0;
    
    N = length(signal);
    if N < fs * 5  % 至少5秒数据以获得好的周期性分析
        return;
    end
    
    % 方法1: 基于自相关的周期性检测
    max_lag = round(fs * 2);  % 最多2秒延迟
    [autocorr_seq, lags] = xcorr(signal, max_lag, 'coeff');
    
    % 取正延迟部分
    autocorr_pos = autocorr_seq(lags >= 0);
    lags_pos = lags(lags >= 0);
    
    % 寻找周期性峰值（排除零延迟）
    [peaks, peak_locs] = findpeaks(autocorr_pos(2:end), ...
        'MinPeakHeight', 0.2, ...
        'MinPeakProminence', 0.1);
    
    if ~isempty(peaks)
        peak_lags = lags_pos(peak_locs + 1);  % +1因为排除了零延迟
        peak_periods = peak_lags / fs;
        
        % 筛选合理的心率周期 (0.2-1.5秒, 40-300 bpm)
        valid_idx = peak_periods >= 0.2 & peak_periods <= 1.5;
        valid_peaks = peaks(valid_idx);
        valid_periods = peak_periods(valid_idx);
        
        if ~isempty(valid_peaks)
            % 分数基于峰值高度和一致性
            peak_heights = valid_peaks;
            period_consistency = 1 - std(valid_periods) / mean(valid_periods);
            
            results.score = mean(peak_heights) * 0.7 + period_consistency * 0.3;
            results.best_alpha = 1 / mean(valid_periods);  % 主要循环频率
            results.confidence = results.score;
            
            if debug_mode
                fprintf('  循环分析: 找到%d个周期, 主要周期=%.3fs (α=%.3fHz), 分数=%.3f\n', ...
                    length(valid_peaks), mean(valid_periods), results.best_alpha, results.score);
            end
        end
    end
    
    % 方法2: 频谱的对称性分析（f 和 f-α）
    if isnan(results.best_alpha) && N >= fs * 10
        % 如果方法1失败，尝试频谱对称性分析
        [psd, freq] = pwelch(signal, [], [], [], fs);
        
        % 尝试不同的α值
        alpha_candidates = linspace(0.5, 3, 20);  % 0.5-3Hz
        symmetry_scores = zeros(size(alpha_candidates));
        
        for i = 1:length(alpha_candidates)
            alpha = alpha_candidates(i);
            score = compute_spectral_symmetry(psd, freq, alpha);
            symmetry_scores(i) = score;
        end
        
        [best_score, best_idx] = max(symmetry_scores);
        if best_score > 0.3
            results.score = best_score;
            results.best_alpha = alpha_candidates(best_idx);
            results.confidence = best_score;
            
            if debug_mode
                fprintf('  频谱对称性分析: α=%.3fHz, 对称性分数=%.3f\n', ...
                    results.best_alpha, best_score);
            end
        end
    end
end

%% ===== 辅助函数3: 计算频谱对称性 =====
function score = compute_spectral_symmetry(psd, freq, alpha)
    % 计算频谱在f和f-α处的对称性
    
    score = 0;
    
    % 归一化频谱
    psd_norm = psd / max(psd);
    
    % 考虑多个频率点
    test_freqs = [1.0, 1.5, 2.0, 2.5, 3.0];  % Hz
    
    symmetry_sum = 0;
    count = 0;
    
    for f_test = test_freqs
        f_low = f_test - alpha;
        
        if f_low > 0 && f_low < max(freq)
            % 插值获取f和f-α处的功率
            power_f = interp1(freq, psd_norm, f_test, 'linear', 0);
            power_f_low = interp1(freq, psd_norm, f_low, 'linear', 0);
            
            if power_f > 0 && power_f_low > 0
                symmetry = min(power_f, power_f_low) / max(power_f, power_f_low);
                symmetry_sum = symmetry_sum + symmetry;
                count = count + 1;
            end
        end
    end
    
    if count > 0
        score = symmetry_sum / count;
    end
end