function features = analyze_frequency_domain(signal, fs, varargin)
    % 基于谐波一致性和循环周期性的频域分析
    % 不进行预设带通滤波，保留原始频谱信息
    
    % 解析输入参数
    p = inputParser;
    addOptional(p, 'analysis_range', [0.1, fs/2], @isnumeric);  % 分析范围
    addOptional(p, 'harmonic_order', 3, @isnumeric);  % 谐波阶数
    addOptional(p, 'alpha_range', [0.05, 0.5], @isnumeric);  % 循环频率α范围
    parse(p, varargin{:});
    
    analysis_range = p.Results.analysis_range;
    harmonic_order = p.Results.harmonic_order;
    alpha_range = p.Results.alpha_range;
    
    N = length(signal);
    
    % ========== 1. 频谱估计（不滤波） ==========
    % 使用多窗谱估计提高精度
    nw = 4;  % 时间带宽积
    [psd, freq] = pmtm(signal, nw, 2^nextpow2(N), fs);
    
    % 限制到分析范围
    valid_idx = freq >= analysis_range(1) & freq <= analysis_range(2);
    freq = freq(valid_idx);
    psd = psd(valid_idx);
    
    % 频谱归一化（用于相对比较）
    psd_norm = psd / max(psd);
    
    % ========== 2. 谐波一致性分析（α, 2α, 3α, ...） ==========
    features.harmonic_analysis = struct();
    
    % 寻找候选基础频率
    [peaks, locs] = findpeaks(psd_norm, 'MinPeakHeight', 0.1, 'MinPeakDistance', 0.1*fs);
    candidate_f0 = freq(locs);
    
    % 对每个候选基础频率检查谐波一致性
    harmonic_scores = zeros(length(candidate_f0), 1);
    harmonic_details = cell(length(candidate_f0), 1);
    
    for i = 1:length(candidate_f0)
        f0 = candidate_f0(i);
        
        % 检查多个谐波
        harmonic_present = zeros(harmonic_order, 1);
        harmonic_ratios = zeros(harmonic_order, 1);
        
        for h = 1:harmonic_order
            harmonic_freq = f0 * h;
            
            % 在谐波频率附近寻找峰值
            search_radius = min(0.05, 0.1*harmonic_freq);  % 5%容差
            search_range = freq >= harmonic_freq*(1-search_radius) & ...
                          freq <= harmonic_freq*(1+search_radius);
            
            if any(search_range)
                % 找到该范围内的最大峰值
                [max_val, max_idx] = max(psd_norm(search_range));
                harmonic_freq_actual = freq(search_range);
                harmonic_freq_actual = harmonic_freq_actual(max_idx);
                
                if max_val > 0.05  % 阈值
                    harmonic_present(h) = 1;
                    harmonic_ratios(h) = max_val / peaks(i);  % 相对于基波的幅度比
                end
            end
        end
        
        % 计算谐波一致性分数
        % 1. 连续谐波存在性
        harmonic_continuity = 0;
        for h = 2:harmonic_order
            if harmonic_present(h-1) && harmonic_present(h)
                harmonic_continuity = harmonic_continuity + 1;
            end
        end
        
        % 2. 谐波幅度规律性（通常递减）
        if sum(harmonic_present) > 1
            present_harmonics = find(harmonic_present);
            harmonic_amps = harmonic_ratios(present_harmonics);
            
            % 检查幅度是否大致递减
            if length(harmonic_amps) > 1
                amp_ratios = harmonic_amps(2:end) ./ harmonic_amps(1:end-1);
                amp_regularity = mean(amp_ratios < 1);  % 应该小于1
            else
                amp_regularity = 0;
            end
        else
            amp_regularity = 0;
        end
        
        % 综合谐波一致性分数
        harmonic_scores(i) = (sum(harmonic_present)/harmonic_order * 0.4) + ...
                            (harmonic_continuity/(harmonic_order-1) * 0.3) + ...
                            (amp_regularity * 0.3);
        
        % 存储详细信息
        harmonic_details{i} = struct(...
            'f0', f0, ...
            'harmonics_present', harmonic_present, ...
            'harmonic_ratios', harmonic_ratios, ...
            'continuity', harmonic_continuity, ...
            'regularity', amp_regularity);
    end
    
    % 选择最佳谐波模式
    if ~isempty(harmonic_scores)
        [best_score, best_idx] = max(harmonic_scores);
        best_harmonic = harmonic_details{best_idx};
        
        features.harmonic_analysis.best_f0 = best_harmonic.f0;
        features.harmonic_analysis.harmonic_score = best_score;
        features.harmonic_analysis.harmonics_present = best_harmonic.harmonics_present;
        features.harmonic_analysis.harmonic_ratios = best_harmonic.harmonic_ratios;
        features.harmonic_analysis.num_harmonics = sum(best_harmonic.harmonics_present);
        
        % 判断是否是心电信号（心电通常有清晰的谐波结构）
        features.is_harmonic_ecg = (best_score > 0.5) && ...
                                  (best_harmonic.f0 > 0.5) && ...
                                  (best_harmonic.f0 < 5.0) && ...
                                  (sum(best_harmonic.harmonics_present) >= 2);
    else
        features.harmonic_analysis.best_f0 = NaN;
        features.harmonic_analysis.harmonic_score = 0;
        features.is_harmonic_ecg = false;
    end
    
    % ========== 3. 循环周期性分析（频率f和f-α） ==========
    features.cyclic_analysis = struct();
    
    % 使用谱相干性/循环谱分析
    % 简化方法：寻找频率对(f, f-α)的相关性
    
    % 选择几个候选频率进行循环分析
    candidate_freqs = candidate_f0(candidate_f0 > 0.5 & candidate_f0 < 10);
    
    if ~isempty(candidate_freqs)
        cyclic_scores = zeros(length(candidate_freqs), 1);
        cyclic_alphas = zeros(length(candidate_freqs), 1);
        
        for i = 1:length(candidate_freqs)
            f = candidate_freqs(i);
            
            % 尝试不同的α值（循环频率）
            alphas = linspace(alpha_range(1), alpha_range(2), 20);
            alpha_scores = zeros(length(alphas), 1);
            
            for j = 1:length(alphas)
                alpha = alphas(j);
                f_minus_alpha = f - alpha;
                
                if f_minus_alpha > 0
                    % 在f和f-α处寻找谱峰
                    [~, idx_f] = min(abs(freq - f));
                    [~, idx_fa] = min(abs(freq - f_minus_alpha));
                    
                    % 检查两个频率是否都有显著能量
                    power_f = psd_norm(idx_f);
                    power_fa = psd_norm(idx_fa);
                    
                    % 循环周期性分数：两个频率的能量相关性
                    % 对于周期信号，f和f-α应该都有能量
                    alpha_scores(j) = min(power_f, power_fa) * 0.5 + ...
                                     (power_f * power_fa) * 0.5;
                end
            end
            
            % 找到最佳α
            [best_alpha_score, best_alpha_idx] = max(alpha_scores);
            cyclic_scores(i) = best_alpha_score;
            cyclic_alphas(i) = alphas(best_alpha_idx);
        end
        
        % 选择最佳循环模式
        [best_cyclic_score, best_cyclic_idx] = max(cyclic_scores);
        
        features.cyclic_analysis.best_f = candidate_freqs(best_cyclic_idx);
        features.cyclic_analysis.best_alpha = cyclic_alphas(best_cyclic_idx);
        features.cyclic_analysis.cyclic_score = best_cyclic_score;
        
        % 判断是否具有循环周期性（心电特征）
        features.is_cyclic_ecg = (best_cyclic_score > 0.3) && ...
                                (candidate_freqs(best_cyclic_idx) > 0.5) && ...
                                (candidate_freqs(best_cyclic_idx) < 5.0);
    else
        features.cyclic_analysis.best_f = NaN;
        features.cyclic_analysis.best_alpha = NaN;
        features.cyclic_analysis.cyclic_score = 0;
        features.is_cyclic_ecg = false;
    end
    
    % ========== 4. 谐波-循环综合分析 ==========
    if ~isnan(features.harmonic_analysis.best_f0) && ~isnan(features.cyclic_analysis.best_f)
        % 检查谐波基础频率和循环频率是否一致
        freq_diff = abs(features.harmonic_analysis.best_f0 - features.cyclic_analysis.best_f);
        features.harmonic_cyclic_consistency = 1 - min(freq_diff / 0.5, 1);  % 0.5Hz容差
        
        % 对于心电信号，α应该接近心率（或心率的一部分）
        % 母心：α ≈ 1-2 Hz，胎心：α ≈ 2-4 Hz
        if features.cyclic_analysis.best_alpha > 0.5 && features.cyclic_analysis.best_alpha < 4
            features.is_likely_ecg = features.harmonic_cyclic_consistency > 0.7;
        else
            features.is_likely_ecg = false;
        end
    else
        features.harmonic_cyclic_consistency = 0;
        features.is_likely_ecg = false;
    end
    
    % ========== 5. 频谱特征补充 ==========
    % 计算频谱熵（衡量复杂度）
    psd_normalized = psd / sum(psd + eps);
    features.spectral_entropy = -sum(psd_normalized .* log2(psd_normalized + eps));
    
    % 计算频谱重心
    features.spectral_centroid = sum(freq .* psd) / sum(psd + eps);
    
    % 计算频谱宽度（二阶矩）
    features.spectral_spread = sqrt(sum(((freq - features.spectral_centroid).^2) .* psd) / sum(psd + eps));
    
    % ========== 6. 特定频带分析（仅用于分类，不用于检测） ==========
    % 母心频带
    maternal_band = [0.67, 3.0];
    maternal_energy = sum(psd(freq >= maternal_band(1) & freq <= maternal_band(2)));
    
    % 胎心频带
    fetal_band = [1.67, 3.0];
    fetal_energy = sum(psd(freq >= fetal_band(1) & freq <= fetal_band(2)));
    
    total_energy = sum(psd);
    
    features.maternal_energy_ratio = maternal_energy / (total_energy + eps);
    features.fetal_energy_ratio = fetal_energy / (total_energy + eps);
    
    % ========== 7. 信号类型判断 ==========
    if features.is_likely_ecg
        if features.harmonic_analysis.best_f0 < 1.5
            features.estimated_type = 'maternal';
            features.ecg_confidence = features.harmonic_analysis.harmonic_score * 0.6 + ...
                                     features.cyclic_analysis.cyclic_score * 0.4;
        elseif features.harmonic_analysis.best_f0 >= 1.5 && features.harmonic_analysis.best_f0 < 5
            features.estimated_type = 'fetal';
            features.ecg_confidence = features.harmonic_analysis.harmonic_score * 0.6 + ...
                                     features.cyclic_analysis.cyclic_score * 0.4;
        else
            features.estimated_type = 'unknown_ecg';
            features.ecg_confidence = 0;
        end
    else
        if features.spectral_entropy > 0.9
            features.estimated_type = 'noise';
        else
            features.estimated_type = 'unknown';
        end
        features.ecg_confidence = 0;
    end
    
    % ========== 8. 调试信息 ==========
    features.debug.freq = freq;
    features.debug.psd = psd;
    features.debug.candidate_f0 = candidate_f0;
    features.debug.harmonic_scores = harmonic_scores;
    
    % ========== 9. 综合评分 ==========
    % 基于谐波一致性和循环周期性的综合心电信号评分
    features.ecg_quality_score = ...
        features.harmonic_analysis.harmonic_score * 0.5 + ...
        features.cyclic_analysis.cyclic_score * 0.3 + ...
        (1 - features.spectral_entropy/max(features.spectral_entropy, 1)) * 0.2;
end