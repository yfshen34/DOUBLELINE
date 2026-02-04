function [snr_db, signal_power, noise_power] = estimate_true_snr(signal, fs, varargin)
    % 估算真实SNR - 针对心电信号优化
    % 方法：基于周期性模板匹配区分信号和噪声
    
    % 参数解析
    p = inputParser;
    addOptional(p, 'method', 'periodic', @ischar);  % 'periodic' 或 'spectral'
    addOptional(p, 'debug', false, @islogical);
    parse(p, varargin{:});
    
    method = p.Results.method;
    debug_mode = p.Results.debug;
    
    N = length(signal);
    if N < fs * 2  % 至少2秒数据
        snr_db = NaN;
        signal_power = NaN;
        noise_power = NaN;
        return;
    end
    
    % 标准化信号
    signal_norm = (signal - mean(signal)) / std(signal);
    
    %% 方法1: 基于周期性模板匹配（适用于有明显心拍的信号）
    if strcmp(method, 'periodic') || strcmp(method, 'auto')
        try
            % 步骤1: 检测心拍位置
            [beat_positions, beat_template] = detect_heartbeats(signal_norm, fs);
            
            if length(beat_positions) >= 3  % 至少3个心拍
                % 步骤2: 重建心电信号
                reconstructed = reconstruct_ecg_from_template(signal_norm, beat_positions, beat_template);
                
                % 步骤3: 计算功率
                signal_power = var(reconstructed);
                noise_component = signal_norm - reconstructed;
                noise_power = var(noise_component);
                
                % 步骤4: 计算SNR (dB)
                snr_db = 10*log10(signal_power / (noise_power + eps));
                
                if debug_mode
                    fprintf('  周期性方法: %d个心拍, SNR=%.1f dB\n', ...
                        length(beat_positions), snr_db);
                end
                
                return;
            end
        catch
            % 如果失败，尝试频谱方法
            if strcmp(method, 'auto')
                method = 'spectral';
            end
        end
    end
    
    %% 方法2: 基于频谱分析（适用于周期性不明显的信号）
    if strcmp(method, 'spectral')
        [psd, freq] = pwelch(signal_norm, hamming(min(N, fs*2)), ...
                            floor(min(N, fs*2)/2), [], fs);
        
        % 心电相关频带
        ecg_band = [0.5, 20];
        
        % 寻找频谱峰值（心电谐波）
        [peak_vals, peak_idx] = findpeaks(psd, 'MinPeakHeight', max(psd)*0.1);
        peak_freqs = freq(peak_idx);
        
        signal_energy = 0;
        noise_energy = 0;
        
        for i = 1:length(freq)
            in_band = freq(i) >= ecg_band(1) && freq(i) <= ecg_band(2);
            
            if in_band
                % 检查是否是峰值附近（±0.5Hz）
                is_signal = false;
                for j = 1:length(peak_freqs)
                    if abs(freq(i) - peak_freqs(j)) < 0.5
                        is_signal = true;
                        break;
                    end
                end
                
                if is_signal
                    signal_energy = signal_energy + psd(i);
                else
                    noise_energy = noise_energy + psd(i);
                end
            else
                % 频带外算噪声
                noise_energy = noise_energy + psd(i);
            end
        end
        
        % 总能量归一化
        total_energy = sum(psd);
        signal_energy_frac = signal_energy / total_energy;
        noise_energy_frac = noise_energy / total_energy;
        
        % 功率估计
        total_power = var(signal_norm);
        signal_power = total_power * signal_energy_frac;
        noise_power = total_power * noise_energy_frac;
        
        snr_db = 10*log10(signal_power / (noise_power + eps));
        
        if debug_mode
            fprintf('  频谱方法: 信号能量占比=%.1f%%, SNR=%.1f dB\n', ...
                signal_energy_frac*100, snr_db);
        end
    else
        % 两种方法都失败
        snr_db = NaN;
        signal_power = var(signal_norm);
        noise_power = 0;
    end
end

%% ===== 辅助函数1: 心拍检测 =====
function [beat_positions, beat_template] = detect_heartbeats(signal, fs)
    % 检测心拍位置并提取平均模板
    
    N = length(signal);
    
    % 方法1: 基于自相关寻找周期性
    max_lag = round(fs * 1.5);  % 最多1.5秒延迟
    [autocorr_seq, lags] = xcorr(signal, max_lag, 'coeff');
    autocorr_seq = autocorr_seq(lags >= 0);
    lags = lags(lags >= 0);
    
    % 寻找周期性峰值（排除零延迟）
    [peaks, peak_locs] = findpeaks(autocorr_seq(round(fs*0.3):end), ...
        'MinPeakHeight', 0.2, ...
        'MinPeakProminence', 0.1, ...
        'MinPeakDistance', round(fs*0.4));  % 至少400ms间隔
    
    if isempty(peaks)
        beat_positions = [];
        beat_template = [];
        return;
    end
    
    % 调整索引（因为从fs*0.3开始）
    peak_locs = peak_locs + round(fs*0.3) - 1;
    beat_periods = lags(peak_locs);
    
    % 计算平均周期
    avg_period = round(mean(beat_periods));
    
    % 寻找时域的心拍（基于R峰检测）
    beat_positions = find_rpeaks_by_amplitude(signal, fs, avg_period);
    
    if length(beat_positions) < 3
        % 如果找不到足够的心拍，使用自相关峰值
        beat_positions = beat_periods(1:min(5, length(beat_periods)));
    end
    
    % 提取并平均心拍模板
    if ~isempty(beat_positions)
        beat_template = extract_beat_template(signal, beat_positions, fs);
    else
        beat_template = [];
    end
end

%% ===== 辅助函数2: 基于幅度的R峰检测 =====
function rpeaks = find_rpeaks_by_amplitude(signal, fs, expected_period)
    % 基于幅度检测R峰
    
    N = length(signal);
    
    % 使用移动窗口寻找局部极大值
    window_size = round(fs * 0.2);  % 200ms窗口
    rpeaks = [];
    
    for i = window_size+1:N-window_size
        window = signal(i-window_size:i+window_size);
        
        % 检查是否是窗口中心的最大值
        [max_val, max_idx] = max(window);
        if max_idx == window_size + 1 && max_val > std(signal) * 2
            % 检查是否与已有R峰太近
            if isempty(rpeaks) || (i - rpeaks(end)) > round(expected_period * 0.4)
                rpeaks = [rpeaks; i];
            end
        end
    end
    
    % 过滤：移除幅度太小的峰值
    if ~isempty(rpeaks)
        peak_amplitudes = signal(rpeaks);
        median_amplitude = median(peak_amplitudes);
        valid_idx = peak_amplitudes > median_amplitude * 0.3;
        rpeaks = rpeaks(valid_idx);
    end
end

%% ===== 辅助函数3: 提取心拍模板 =====
function template = extract_beat_template(signal, beat_positions, fs)
    % 从检测到的心拍位置提取平均模板
    
    template_length = round(fs * 0.8);  % 800ms模板
    num_beats = min(10, length(beat_positions));
    
    beats = zeros(template_length, num_beats);
    
    for i = 1:num_beats
        pos = beat_positions(i);
        start_idx = max(1, pos - round(template_length/3));
        end_idx = min(length(signal), start_idx + template_length - 1);
        
        if end_idx - start_idx + 1 == template_length
            beat_segment = signal(start_idx:end_idx);
            beats(:, i) = beat_segment;
        end
    end
    
    % 移除全零的列
    valid_beats = beats(:, any(beats ~= 0, 1));
    
    if ~isempty(valid_beats)
        % 对齐心拍（基于互相关）
        aligned_beats = align_beats(valid_beats);
        
        % 平均模板
        template = mean(aligned_beats, 2);
        
        % 归一化
        template = template / max(abs(template));
    else
        template = [];
    end
end

%% ===== 辅助函数4: 对齐心拍 =====
function aligned_beats = align_beats(beats)
    % 通过互相关对齐心拍
    
    [n_samples, n_beats] = size(beats);
    aligned_beats = zeros(size(beats));
    
    % 使用第一个心拍作为参考
    ref_beat = beats(:, 1);
    
    for i = 1:n_beats
        current_beat = beats(:, i);
        
        % 计算互相关
        [xc, lags] = xcorr(ref_beat, current_beat);
        
        % 找到最大相关的位置
        [~, max_idx] = max(abs(xc));
        shift = lags(max_idx);
        
        % 对齐
        if shift >= 0
            aligned_beats(1:n_samples-shift, i) = current_beat(shift+1:end);
        else
            shift = -shift;
            aligned_beats(shift+1:end, i) = current_beat(1:n_samples-shift);
        end
    end
end

%% ===== 辅助函数5: 从模板重建信号 =====
function reconstructed = reconstruct_ecg_from_template(signal, beat_positions, template)
    % 使用心拍模板重建信号
    
    N = length(signal);
    template_length = length(template);
    reconstructed = zeros(N, 1);
    
    num_beats = min(10, length(beat_positions));
    
    for i = 1:num_beats
        pos = beat_positions(i);
        
        % 确定模板放置位置
        template_start = round(pos - template_length/3);
        
        % 确保在信号范围内
        if template_start >= 1 && template_start + template_length - 1 <= N
            reconstructed(template_start:template_start+template_length-1) = ...
                reconstructed(template_start:template_start+template_length-1) + template;
        end
    end
    
    % 归一化重建信号
    if max(abs(reconstructed)) > 0
        reconstructed = reconstructed / max(abs(reconstructed)) * max(abs(signal));
    end
end

%% ===== 简单版本的SNR估算（如果上面的太复杂） =====
function [snr_db, signal_power, noise_power] = estimate_snr_simple(signal, fs)
    % 简化的SNR估算，基于带通滤波
    
    N = length(signal);
    
    % 心电频带
    f_low = 0.5;
    f_high = 40;
    
    % 设计带通滤波器
    [b, a] = butter(4, [f_low, f_high]/(fs/2), 'bandpass');
    
    % 提取心电成分
    ecg_component = filtfilt(b, a, signal);
    
    % 噪声成分 = 原始 - 心电成分
    noise_component = signal - ecg_component;
    
    % 计算功率
    signal_power = var(ecg_component);
    noise_power = var(noise_component);
    
    % SNR (dB)
    snr_db = 10*log10(signal_power / (noise_power + eps));
end