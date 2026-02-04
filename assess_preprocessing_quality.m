function [is_acceptable, assessment] = assess_preprocessing_quality(signal_orig, signal_proc, fs)
    % 评估预处理是否可接受
    % 输出：is_acceptable (布尔值)，assessment (结构体包含详细评估)
    
    assessment = struct();
    
    %% 1. 关键指标计算
    % SNR变化
    snr_orig = estimate_snr_practical(signal_orig, fs);
    snr_proc = estimate_snr_practical(signal_proc, fs);
    snr_change = snr_proc - snr_orig;
    
    % 心电频段能量变化
    [bands_orig, names] = get_ecg_band_energies(signal_orig, fs);
    [bands_proc, ~] = get_ecg_band_energies(signal_proc, fs);
    
    % QRS特征保留度
    qrs_preservation = assess_qrs_preservation(signal_orig, signal_proc, fs);
    
    %% 2. 核心判断标准（根据你的需求定制）
    % 标准1: SNR下降不超过6dB（对应信号功率减少到1/4）
    criterion_snr = snr_change >= -6;
    
    % 标准2: 心电主要频段（母心+胎心）能量减少不超过40%
    ecg_energy_orig = bands_orig.maternal + bands_orig.fetal;
    ecg_energy_proc = bands_proc.maternal + bands_proc.fetal;
    ecg_energy_loss = (ecg_energy_orig - ecg_energy_proc) / ecg_energy_orig;
    criterion_energy = ecg_energy_loss <= 0.4;  % 不超过40%损失
    
    % 标准3: QRS特征保留度不低于60%
    criterion_qrs = qrs_preservation >= 0.6;
    
    % 标准4: 心率估计误差不超过10%
    hr_error = assess_hr_estimation_error(signal_orig, signal_proc, fs);
    criterion_hr = hr_error <= 0.1;  % 10%误差
    
    %% 3. 综合判断
    is_acceptable = criterion_snr && criterion_energy && criterion_qrs && criterion_hr;
    
    %% 4. 详细评估报告
    assessment.snr_change_db = snr_change;
    assessment.ecg_energy_loss_pct = ecg_energy_loss * 100;
    assessment.qrs_preservation_pct = qrs_preservation * 100;
    assessment.hr_error_pct = hr_error * 100;
    assessment.criteria = struct(...
        'snr_ok', criterion_snr, ...
        'energy_ok', criterion_energy, ...
        'qrs_ok', criterion_qrs, ...
        'hr_ok', criterion_hr);
    
    assessment.recommendation = get_recommendation(assessment);
end

%% ===== 实用SNR估算（更鲁棒）=====
function snr_db = estimate_snr_practical(signal, fs)
    % 实用的SNR估算，避免findpeaks错误
    
    N = length(signal);
    if N < fs
        snr_db = NaN;
        return;
    end
    
    % 方法：基于频谱的能量比例
    [psd, freq] = pwelch(signal, hamming(min(N, 2*fs)), [], [], fs);
    
    % 心电信号频带 (0.5-40Hz)
    ecg_band = [0.5, 40];
    noise_band_low = [0, 0.5];      % 极低频噪声
    noise_band_high = [40, fs/2];   % 高频噪声
    
    % 计算能量
    ecg_energy = sum(psd(freq >= ecg_band(1) & freq <= ecg_band(2)));
    noise_energy = sum(psd(freq < noise_band_low(2))) + ...
                   sum(psd(freq > noise_band_high(1) & freq <= noise_band_high(2)));
    
    % 如果噪声能量很小，使用总能量的一定比例
    total_energy = sum(psd);
    if noise_energy < total_energy * 0.05
        % 假设心电信号占总能量的70%
        ecg_energy = total_energy * 0.7;
        noise_energy = total_energy * 0.3;
    end
    
    snr_db = 10*log10(ecg_energy / (noise_energy + eps));
end

%% ===== QRS特征保留度评估 =====
function preservation = assess_qrs_preservation(signal_orig, signal_proc, fs)
    % 评估QRS特征的保留程度
    
    % 1. 峰值检测（简化版，避免findpeaks问题）
    peaks_orig = find_simple_peaks(signal_orig, fs);
    peaks_proc = find_simple_peaks(signal_proc, fs);
    
    if isempty(peaks_orig) || isempty(peaks_proc)
        preservation = 0;
        return;
    end
    
    % 2. 匹配峰值（时间对齐）
    matched = 0;
    tolerance = round(0.05 * fs);  % 50ms容差
    
    for i = 1:min(length(peaks_orig), 10)  % 最多检查10个峰值
        orig_pos = peaks_orig(i);
        
        % 在处理后信号中寻找最近的峰值
        [min_dist, ~] = min(abs(peaks_proc - orig_pos));
        
        if min_dist <= tolerance
            matched = matched + 1;
        end
    end
    
    preservation = matched / min(length(peaks_orig), 10);
end

function peaks = find_simple_peaks(signal, fs)
    % 简单的峰值检测，不依赖findpeaks
    
    N = length(signal);
    signal_norm = (signal - mean(signal)) / std(signal);
    
    % 使用移动窗口寻找局部极大值
    window = round(0.1 * fs);  % 100ms窗口
    peaks = [];
    
    for i = window+1:N-window
        left_max = max(signal_norm(i-window:i-1));
        right_max = max(signal_norm(i+1:i+window));
        current = signal_norm(i);
        
        if current > left_max && current > right_max && current > 2.5  % 阈值
            % 检查是否与上一个峰值太近
            if isempty(peaks) || (i - peaks(end)) > round(0.3 * fs)  % 至少300ms间隔
                peaks = [peaks; i];
            end
        end
    end
    
    % 限制峰值数量
    if length(peaks) > 20
        peaks = peaks(1:20);
    end
end

%% ===== 心率估计误差评估 =====
function hr_error = assess_hr_estimation_error(signal_orig, signal_proc, fs)
    % 评估心率估计的误差
    
    hr_orig = estimate_heart_rate_simple(signal_orig, fs);
    hr_proc = estimate_heart_rate_simple(signal_proc, fs);
    
    if isnan(hr_orig) || isnan(hr_proc)
        hr_error = 1;  % 如果无法估计，认为100%误差
    else
        hr_error = abs(hr_orig - hr_proc) / hr_orig;
    end
end

function hr = estimate_heart_rate_simple(signal, fs)
    % 简单的心率估计
    
    peaks = find_simple_peaks(signal, fs);
    
    if length(peaks) < 3
        hr = NaN;
        return;
    end
    
    % 计算RR间隔
    rr_intervals = diff(peaks) / fs;  % 秒
    
    % 移除异常间隔（<0.3s或>1.5s）
    valid_intervals = rr_intervals(rr_intervals > 0.3 & rr_intervals < 1.5);
    
    if length(valid_intervals) < 2
        hr = NaN;
        return;
    end
    
    avg_rr = mean(valid_intervals);
    hr = 60 / avg_rr;  % bpm
end

%% ===== 频段能量计算 =====
function [bands, names] = get_ecg_band_energies(signal, fs)
    % 获取心电相关频段能量
    
    [psd, freq] = pwelch(signal, [], [], [], fs);
    
    % 定义频段
    bands.maternal = sum(psd(freq >= 0.67 & freq <= 3.0));
    bands.fetal = sum(psd(freq >= 1.67 & freq <= 5.0));
    bands.qrs = sum(psd(freq >= 5 & freq <= 15));
    bands.total = sum(psd);
    
    % 转换为百分比
    fields = fieldnames(bands);
    for i = 1:length(fields)
        if ~strcmp(fields{i}, 'total')
            bands.(fields{i}) = 100 * bands.(fields{i}) / bands.total;
        end
    end
    
    names = {'maternal', 'fetal', 'qrs'};
end

%% ===== 推荐建议生成 =====
function recommendation = get_recommendation(assessment)
    % 根据评估结果生成建议
    
    if assessment.snr_change_db > 0
        snr_msg = sprintf('SNR改善%.1f dB', assessment.snr_change_db);
    else
        snr_msg = sprintf('SNR下降%.1f dB', abs(assessment.snr_change_db));
    end
    
    recommendation = sprintf('评估结果:\n');
    recommendation = [recommendation, sprintf('  • SNR变化: %s\n', snr_msg)];
    recommendation = [recommendation, sprintf('  • 心电能量损失: %.1f%%\n', assessment.ecg_energy_loss_pct)];
    recommendation = [recommendation, sprintf('  • QRS特征保留: %.1f%%\n', assessment.qrs_preservation_pct)];
    recommendation = [recommendation, sprintf('  • 心率估计误差: %.1f%%\n', assessment.hr_error_pct)];
    
    % 决策建议
    if all(struct2array(assessment.criteria))
        recommendation = [recommendation, sprintf('\n✅ 预处理可接受\n')];
        recommendation = [recommendation, sprintf('   所有指标在可接受范围内\n')];
    else
        recommendation = [recommendation, sprintf('\n⚠ 预处理存在问题:\n')];
        
        if ~assessment.criteria.snr_ok
            recommendation = [recommendation, sprintf('   • SNR下降过多 (>6dB)\n')];
        end
        if ~assessment.criteria.energy_ok
            recommendation = [recommendation, sprintf('   • 心电能量损失过大 (>40%%)\n')];
        end
        if ~assessment.criteria.qrs_ok
            recommendation = [recommendation, sprintf('   • QRS特征保留不足 (<60%%)\n')];
        end
        if ~assessment.criteria.hr_ok
            recommendation = [recommendation, sprintf('   • 心率估计误差过大 (>10%%)\n')];
        end
        
        recommendation = [recommendation, sprintf('\n建议: 调整预处理参数或简化预处理流程\n')];
    end
end