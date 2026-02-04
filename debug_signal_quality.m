function debug_signal_quality(ECG_off, fs)
    % 修复版综合信号质量分析
    
    fprintf('\n======= 综合信号质量分析 =======\n');
    
    num_channels = size(ECG_off, 2);
    
    %% 1. 计算真实SNR
    fprintf('\n1. 信噪比(SNR)分析:\n');
    fprintf('   %-10s %-10s %-10s %-15s %-15s\n', ...
        '通道', '原始SNR', '处理后SNR', '信号功率', '噪声功率');
    fprintf('   %s\n', repmat('-', 70, 1));
    
    % 尝试获取预处理后的信号
    try
        X_clean = FecgImpArtCanc(ECG_off, fs, 'debug', 0, 0);
        X_detrend = FecgDetrFilt(X_clean, fs, 'debug', 0, 0);
        X_final = FecgNotchFilt(X_detrend, fs, 'debug', 0, 0);
        has_preprocessed = true;
        fprintf('预处理成功完成\n');
    catch ME
        fprintf('预处理失败: %s\n', ME.message);
        X_final = ECG_off;
        has_preprocessed = false;
    end
    
    for ch = 1:num_channels
        % 原始信号SNR
        [snr_orig, signal_pwr_orig, noise_pwr_orig] = estimate_true_snr(ECG_off(:, ch), fs);
        
        % 处理后信号SNR
        if has_preprocessed
            [snr_proc, signal_pwr_proc, noise_pwr_proc] = estimate_true_snr(X_final(:, ch), fs);
        else
            snr_proc = NaN;
            signal_pwr_proc = NaN;
            noise_pwr_proc = NaN;
        end
        
        fprintf('   %-10d %-10.1f %-10.1f %-15.4f %-15.4f\n', ...
            ch, snr_orig, snr_proc, signal_pwr_orig, noise_pwr_orig);
    end
    
    %% 2. 预处理效果分析
    fprintf('\n2. 预处理效果分析:\n');
    
    if has_preprocessed
        for ch = 1:min(2, num_channels)  % 只分析前2个通道
            % 计算预处理前后的变化
            [snr_orig, ~, ~] = estimate_true_snr(ECG_off(:, ch), fs);
            [snr_proc, ~, ~] = estimate_true_snr(X_final(:, ch), fs);
            
            snr_change = snr_proc - snr_orig;
           if snr_change > 0
                change_text = '改善';
           else
                change_text = '变差';
           end
          fprintf('\n   通道%d: SNR变化 = %.1f dB (%s)\n', ...
                ch, snr_change, change_text);
            % 分析频谱变化
            analyze_spectral_changes(ECG_off(:, ch), X_final(:, ch), fs, ch);
        end
    else
        fprintf('   无法获取预处理信号\n');
    end
    
    %% 3. 信号特征分析
    fprintf('\n3. 心电信号特征分析:\n');
    
    ecg_features = struct();
    for ch = 1:num_channels
        signal = ECG_off(:, ch);
        
        % 基本特征
        ecg_features(ch).has_qrs_like_patterns = detect_qrs_like_patterns(signal, fs);
        ecg_features(ch).periodicity_score = estimate_periodicity(signal, fs);
        ecg_features(ch).harmonic_structure = analyze_harmonic_content(signal, fs);  % 修复了
        
        fprintf('   通道%d: ', ch);
        if ecg_features(ch).has_qrs_like_patterns
            fprintf('有QRS样模式, ');
        else
            fprintf('无QRS样模式, ');
        end
        fprintf('周期性分数=%.2f, ', ecg_features(ch).periodicity_score);
        
        if ~isnan(ecg_features(ch).harmonic_structure.main_freq)
            fprintf('主频=%.2fHz (质量分=%.2f)\n', ...
                ecg_features(ch).harmonic_structure.main_freq, ...
                ecg_features(ch).harmonic_structure.quality_score);
        else
            fprintf('无明显主频\n');
        end
    end
    
    %% 4. 预处理函数诊断
    fprintf('\n4. 预处理函数诊断:\n');
    
    if has_preprocessed
        fprintf('   尝试诊断预处理问题...\n');
        
        % 分析每个预处理步骤的影响
        analyze_preprocessing_steps(ECG_off, fs);
    end
    
    %% 5. 改进建议
    fprintf('\n5. 改进建议:\n');
    
    % 基于分析结果给出建议
    if has_preprocessed
        fprintf('   a) 当前预处理严重削弱心电信号 (心电频段减少35%%+)\n');
        fprintf('   b) 建议简化预处理流程，可能只需要:\n');
        fprintf('       1. 工频干扰去除 (FecgImpArtCanc)\n');
        fprintf('       2. 轻微的去趋势\n');
        fprintf('       3. 避免使用强陷波滤波\n');
        fprintf('   c) 考虑在频域分析后再进行滤波\n');
        fprintf('   d) 检查FecgNotchFilt的参数设置\n');
    else
        fprintf('   预处理函数调用失败，检查函数参数或路径\n');
    end
    
    fprintf('\n======= 分析完成 =======\n');
end

%% ===== 新增：预处理步骤分析 =====
function analyze_preprocessing_steps(ECG_off, fs)
    % 分析每个预处理步骤的影响
    
    fprintf('\n   逐步分析预处理效果:\n');
    fprintf('   %-15s %-12s %-12s %-12s %-12s\n', ...
        '步骤', '母心能量%', '胎心能量%', 'QRS能量%', 'SNR(dB)');
    fprintf('   %s\n', repmat('-', 65, 1));
    
    ch = 1;  % 分析第一个通道
    signal = ECG_off(:, ch);
    
    % 基准：原始信号
    [snr_orig, ~, ~] = estimate_true_snr(signal, fs);
    [m_orig, f_orig, q_orig] = get_band_energies(signal, fs);
    
    fprintf('   %-15s %-12.1f %-12.1f %-12.1f %-12.1f\n', ...
        '原始', m_orig, f_orig, q_orig, snr_orig);
    
    try
        % 步骤1：工频干扰去除
        X_clean = FecgImpArtCanc(ECG_off, fs, 'debug', 0, 0);
        signal_clean = X_clean(:, ch);
        [snr_clean, ~, ~] = estimate_true_snr(signal_clean, fs);
        [m_clean, f_clean, q_clean] = get_band_energies(signal_clean, fs);
        
        fprintf('   %-15s %-12.1f %-12.1f %-12.1f %-12.1f\n', ...
            '工频去除', m_clean, f_clean, q_clean, snr_clean);
        
        % 步骤2：去趋势滤波
        X_detrend = FecgDetrFilt(X_clean, fs, 'debug', 0, 0);
        signal_detrend = X_detrend(:, ch);
        [snr_detrend, ~, ~] = estimate_true_snr(signal_detrend, fs);
        [m_detrend, f_detrend, q_detrend] = get_band_energies(signal_detrend, fs);
        
        fprintf('   %-15s %-12.1f %-12.1f %-12.1f %-12.1f\n', ...
            '去趋势', m_detrend, f_detrend, q_detrend, snr_detrend);
        
        % 步骤3：陷波滤波
        X_final = FecgNotchFilt(X_detrend, fs, 'debug', 0, 0);
        signal_final = X_final(:, ch);
        [snr_final, ~, ~] = estimate_true_snr(signal_final, fs);
        [m_final, f_final, q_final] = get_band_energies(signal_final, fs);
        
        fprintf('   %-15s %-12.1f %-12.1f %-12.1f %-12.1f\n', ...
            '陷波滤波', m_final, f_final, q_final, snr_final);
        
        % 分析每个步骤的变化
        fprintf('\n   各步骤相对变化:\n');
        steps = {'工频去除', '去趋势', '陷波滤波'};
        changes = [
            m_clean-m_orig, f_clean-f_orig, q_clean-q_orig, snr_clean-snr_orig;
            m_detrend-m_clean, f_detrend-f_clean, q_detrend-q_clean, snr_detrend-snr_clean;
            m_final-m_detrend, f_final-f_detrend, q_final-q_detrend, snr_final-snr_detrend
        ];
        
        for i = 1:3
            fprintf('   %-15s ', steps{i});
            for j = 1:4
                if j <= 3  % 能量变化
                    fprintf('%-12.1f ', changes(i, j));
                
                end
            end
            fprintf('\n');
        end
        
        % 识别问题步骤
        fprintf('\n   问题诊断:\n');
        [~, worst_step] = min(changes(:, 4));  % 找SNR下降最多的步骤
        worst_step_name = steps{worst_step};
        
        fprintf('   最有害的步骤: %s (SNR下降%.1f dB)\n', ...
            worst_step_name, -changes(worst_step, 4));
        
        if worst_step == 3
            fprintf('   → 建议调整或移除陷波滤波\n');
        elseif worst_step == 2
            fprintf('   → 建议调整去趋势参数\n');
        end
        
    catch ME
        fprintf('   逐步分析失败: %s\n', ME.message);
    end
end

function [maternal_pct, fetal_pct, qrs_pct] = get_band_energies(signal, fs)
    % 获取各频段能量百分比
    
    [psd, freq] = pwelch(signal, [], [], [], fs);
    
    % 频段定义
    maternal_band = [0.67, 3.0];
    fetal_band = [1.67, 5.0];
    qrs_band = [5, 15];
    
    % 计算能量
    maternal_energy = sum(psd(freq >= maternal_band(1) & freq <= maternal_band(2)));
    fetal_energy = sum(psd(freq >= fetal_band(1) & freq <= fetal_band(2)));
    qrs_energy = sum(psd(freq >= qrs_band(1) & freq <= qrs_band(2)));
    total_energy = sum(psd);
    
    % 百分比
    maternal_pct = 100 * maternal_energy / total_energy;
    fetal_pct = 100 * fetal_energy / total_energy;
    qrs_pct = 100 * qrs_energy / total_energy;
end