function plot_ica_ecg_results(ECG_raw, S, fs, source_info, window_start, window_end)
    % 可视化ICA分解结果（波形+BPM+频域）
    % 输入：
    %   ECG_raw - 原始多通道心电信号 (n_samples × n_channels)
    %   S       - ICA分离后的源信号 (n_samples × n_sources)
    %   fs      - 采样频率 (Hz)
    %   source_info - 源信息结构体（含maternal_idx/fetal_idx/心率等）
    %   window_start/window_end - 窗口时间（秒），用于标题标注
    
    % ========== 1. 预处理：生成时间轴 + 提取母心/胎心源 ==========
    n_samples = size(ECG_raw, 1);
    time_axis = linspace(window_start, window_end, n_samples); % 窗口时间轴
    maternal_idx = source_info.maternal_idx;
    fetal_idx = source_info.fetal_idx;
    
    % 提取母心/胎心源（去直流，方便对比）
    maternal_source = S(:, maternal_idx) - mean(S(:, maternal_idx));
    fetal_source = S(:, fetal_idx) - mean(S(:, fetal_idx));
    
    % ========== 2. 计算实时BPM（滑动窗口法，模拟“实时”效果） ==========
    window_len_bpm = round(1 * fs); % 1秒滑动窗口（平衡实时性和准确性）
    step_len = round(0.2 * fs);     % 0.2秒步长（每秒更新5次）
    maternal_bpm = calculate_realtime_bpm(maternal_source, fs, window_len_bpm, step_len);
    fetal_bpm = calculate_realtime_bpm(fetal_source, fs, window_len_bpm, step_len);
    bpm_time_axis = linspace(window_start + window_len_bpm/fs, window_end, length(maternal_bpm));
    
    % ========== 3. 生成核心验证图 ==========
    figure('Position', [100, 100, 1200, 800], 'Color', 'white');
    
    % ------------------ 子图1：原始信号 + 分离后波形对比 ------------------
    subplot(3,1,1);
    % 绘制原始信号（选母心最强通道）
    plot(time_axis, ECG_raw(:,1)/max(abs(ECG_raw(:,1))), 'gray', 'LineWidth', 0.8, 'DisplayName', '原始信号'); hold on;
    % 绘制分离的母心（归一化）
    plot(time_axis, maternal_source/max(abs(maternal_source)), 'r', 'LineWidth', 1, 'DisplayName', ['母心（源', num2str(maternal_idx), '）']);
    % 绘制分离的胎心（归一化，放大2倍方便看）
    plot(time_axis, 2*fetal_source/max(abs(fetal_source)), 'b', 'LineWidth', 1, 'DisplayName', ['胎心（源', num2str(fetal_idx), '）']);
    xlabel('时间 (秒)'); ylabel('归一化幅值');
    title(['[', num2str(window_start), '-', num2str(window_end), '秒] 原始信号 vs ICA分离波形']);
    legend('Location', 'best'); grid on;
    
    % ------------------ 子图2：实时BPM趋势 ------------------
    subplot(3,1,2);
    plot(bpm_time_axis, maternal_bpm, 'r', 'LineWidth', 1.5, 'DisplayName', '母心BPM'); hold on;
    plot(bpm_time_axis, fetal_bpm, 'b', 'LineWidth', 1.5, 'DisplayName', '胎心BPM');
    % 标注正常心率范围
    yline(40, 'r--', 'LineWidth', 0.5); yline(110, 'r--', 'LineWidth', 0.5); % 母心正常范围
    yline(90, 'b--', 'LineWidth', 0.5); yline(180, 'b--', 'LineWidth', 0.5); % 胎心正常范围
    xlabel('时间 (秒)'); ylabel('心率 (BPM)');
    title('实时心率趋势（1秒滑动窗口）');
    ylim([30, 200]); % 心率显示范围
    legend('Location', 'best'); grid on;
    
    % ------------------ 子图3：频域验证（功率谱） ------------------
    subplot(3,1,3);
    % 母心功率谱
    [pxx_m, f_m] = pwelch(maternal_source, hamming(round(fs*4)), fs*3, fs*4, fs);
    plot(f_m, 10*log10(pxx_m/max(pxx_m)), 'r', 'LineWidth', 1.2, 'DisplayName', ['母心（峰值：', num2str(source_info.source_quality.maternal_hr), 'BPM）']); hold on;
    % 胎心功率谱
    [pxx_f, f_f] = pwelch(fetal_source, hamming(round(fs*4)), fs*3, fs*4, fs);
    plot(f_f, 10*log10(pxx_f/max(pxx_f)), 'b', 'LineWidth', 1.2, 'DisplayName', ['胎心（峰值：', num2str(source_info.source_quality.fetal_hr), 'BPM）']);
    % 标注心率对应的频率
    xline(source_info.source_quality.maternal_hr/60, 'r--', 'LineWidth', 0.5);
    xline(source_info.source_quality.fetal_hr/60, 'b--', 'LineWidth', 0.5);
    xlabel('频率 (Hz)'); ylabel('归一化功率谱 (dB)');
    title('频域验证（功率谱）');
    xlim([0.5, 3.5]); % 覆盖40-210BPM
    legend('Location', 'best'); grid on;
    
    % 保存图片（可选）
    saveas(gcf, ['ICA_结果_', num2str(window_start), '-', num2str(window_end), '秒.png']);
end

% ========== 辅助函数：计算实时BPM（滑动窗口） ==========
function bpm = calculate_realtime_bpm(signal, fs, window_len, step_len)
    n_samples = length(signal);
    n_windows = floor((n_samples - window_len)/step_len) + 1;
    bpm = zeros(n_windows, 1);
    
    for i = 1:n_windows
        % 提取滑动窗口
        start_idx = (i-1)*step_len + 1;
        end_idx = start_idx + window_len - 1;
        if end_idx > n_samples, end_idx = n_samples; end
        win_signal = signal(start_idx:end_idx);
        
        % 窗口内频域分析算BPM
        [pxx, f] = pwelch(win_signal, hamming(window_len), round(window_len*0.5), window_len, fs);
        [~, max_idx] = max(pxx);
        peak_freq = f(max_idx);
        bpm(i) = peak_freq * 60;
        
        % 合理性修正：超出范围的BPM替换为前一个值
        if i > 1 && (bpm(i) < 30 || bpm(i) > 250)
            bpm(i) = bpm(i-1);
        end
    end
end