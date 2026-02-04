function analyze_spectral_changes(signal_orig, signal_proc, fs, channel_num)
    % 分析预处理前后的频谱变化
    
    % 参数
    N = length(signal_orig);
    t = (0:N-1)/fs;
    
    % 计算频谱
    [psd_orig, freq] = pwelch(signal_orig, hamming(min(N, fs*2)), ...
                              floor(min(N, fs*2)/2), [], fs);
    [psd_proc, ~] = pwelch(signal_proc, hamming(min(N, fs*2)), ...
                           floor(min(N, fs*2)/2), [], fs);
    
    % 限制频率范围到心电相关频段
    max_freq = 40;
    idx = freq <= max_freq;
    freq = freq(idx);
    psd_orig = psd_orig(idx);
    psd_proc = psd_proc(idx);
    
    % 归一化（用于比较）
    psd_orig_norm = psd_orig / max(psd_orig);
    psd_proc_norm = psd_proc / max(psd_proc);
    
    % 计算变化
    psd_diff = psd_proc_norm - psd_orig_norm;
    
    % 分析关键频段
    bands = struct();
    
    % 母心频段
    bands.maternal = [0.67, 3.0];  % 40-180 bpm
    bands.fetal = [1.67, 5.0];     % 100-300 bpm
    bands.qrs = [5, 15];           % QRS复合波频段
    bands.noise_low = [0.1, 0.5];  % 低频噪声
    bands.noise_high = [35, 40];   % 高频噪声
    
    band_names = fieldnames(bands);
    band_changes = struct();
    
    fprintf('\n   频谱变化分析（通道%d）:\n', channel_num);
    fprintf('   %-15s %-12s %-12s %-12s\n', ...
        '频段', '原始能量', '处理后能量', '变化');
    fprintf('   %s\n', repmat('-', 55, 1));
    
    for i = 1:length(band_names)
        band_name = band_names{i};
        band_range = bands.(band_name);
        
        % 计算频段能量
        idx_band = freq >= band_range(1) & freq <= band_range(2);
        
        energy_orig = sum(psd_orig(idx_band));
        energy_proc = sum(psd_proc(idx_band));
        total_energy_orig = sum(psd_orig);
        total_energy_proc = sum(psd_proc);
        
        % 相对能量百分比
        pct_orig = 100 * energy_orig / total_energy_orig;
        pct_proc = 100 * energy_proc / total_energy_proc;
        pct_change = pct_proc - pct_orig;
        
        % 存储结果
        band_changes.(band_name).pct_orig = pct_orig;
        band_changes.(band_name).pct_proc = pct_proc;
        band_changes.(band_name).pct_change = pct_change;
        band_changes.(band_name).abs_change = energy_proc - energy_orig;
        
        % 输出
        fprintf('   %-15s %-12.1f%% %-12.1f%% %-12.1f%%\n', ...
            band_name, pct_orig, pct_proc, pct_change);
        
        % 判断变化好坏
        switch band_name
            case {'maternal', 'fetal', 'qrs'}
                % 心电相关频段：增加为好
                if pct_change > 0.5
                    fprintf('      → 有益变化 (心电成分增强)\n');
                elseif pct_change < -0.5
                    fprintf('      → 有害变化 (心电成分减弱)\n');
                end
                
            case {'noise_low', 'noise_high'}
                % 噪声频段：减少为好
                if pct_change < -0.5
                    fprintf('      → 有益变化 (噪声抑制)\n');
                elseif pct_change > 0.5
                    fprintf('      → 有害变化 (噪声增强)\n');
                end
        end
    end
    
    % 计算总体变化指标
    % 心电频段总变化
    ecg_bands = {'maternal', 'fetal', 'qrs'};
    total_ecg_change = 0;
    for i = 1:length(ecg_bands)
        total_ecg_change = total_ecg_change + band_changes.(ecg_bands{i}).pct_change;
    end
    
    % 噪声频段总变化
    noise_bands = {'noise_low', 'noise_high'};
    total_noise_change = 0;
    for i = 1:length(noise_bands)
        total_noise_change = total_noise_change + band_changes.(noise_bands{i}).pct_change;
    end
    
    fprintf('\n   总体评价:\n');
    fprintf('     • 心电相关频段总变化: %+.1f%%\n', total_ecg_change);
    fprintf('     • 噪声频段总变化: %+.1f%%\n', total_noise_change);
    
    if total_ecg_change > 1 && total_noise_change < 0
        fprintf('     • 结论: 预处理有益 (增强信号, 抑制噪声)\n');
    elseif total_ecg_change < 0 && total_noise_change > 0
        fprintf('     • 结论: 预处理有害 (削弱信号, 增强噪声)\n');
    else
        fprintf('     • 结论: 预处理效果不明显或混合\n');
    end
    
    % 可视化（可选）
    if false  % 设为true以显示频谱变化图
        figure('Position', [100, 100, 1000, 600]);
        
        % 子图1: 原始和处理后频谱对比
        subplot(2, 2, 1);
        semilogy(freq, psd_orig, 'b', 'LineWidth', 1.5);
        hold on;
        semilogy(freq, psd_proc, 'r', 'LineWidth', 1.5);
        xlabel('频率 (Hz)');
        ylabel('功率谱密度');
        title(sprintf('通道%d: 预处理前后频谱对比', channel_num));
        legend('原始', '处理后', 'Location', 'best');
        grid on;
        xlim([0, 40]);
        
        % 标记关键频段
        colors = {'g', 'm', 'c', 'y', 'k'};
        for i = 1:length(band_names)
            band_range = bands.(band_names{i});
            y_lim = ylim;
            patch([band_range(1), band_range(2), band_range(2), band_range(1)], ...
                  [y_lim(1), y_lim(1), y_lim(2), y_lim(2)], ...
                  colors{mod(i-1, length(colors))+1}, ...
                  'FaceAlpha', 0.1, 'EdgeColor', 'none');
        end
        
        % 子图2: 频谱差异
        subplot(2, 2, 2);
        plot(freq, psd_diff, 'k', 'LineWidth', 1.5);
        hold on;
        plot([0, max_freq], [0, 0], 'r--', 'LineWidth', 1);
        xlabel('频率 (Hz)');
        ylabel('功率变化 (归一化)');
        title('频谱变化 (处理后 - 原始)');
        grid on;
        xlim([0, 40]);
        ylim([-1, 1]);
        
        % 子图3: 频段能量变化百分比
        subplot(2, 2, 3);
        pct_changes = zeros(length(band_names), 1);
        for i = 1:length(band_names)
            pct_changes(i) = band_changes.(band_names{i}).pct_change;
        end
        bar(pct_changes);
        set(gca, 'XTickLabel', band_names, 'XTickLabelRotation', 45);
        ylabel('能量变化百分比 (%)');
        title('各频段能量变化');
        grid on;
        
        % 子图4: 时域信号对比
        subplot(2, 2, 4);
        plot(t, signal_orig, 'b', 'LineWidth', 1);
        hold on;
        plot(t, signal_proc, 'r', 'LineWidth', 1);
        xlabel('时间 (s)');
        ylabel('幅值');
        title('时域信号对比');
        legend('原始', '处理后', 'Location', 'best');
        grid on;
        xlim([0, min(5, max(t))]);  % 只显示前5秒
        
        sgtitle(sprintf('通道%d预处理分析', channel_num));
    end
    
    % 关键发现总结
    fprintf('\n   关键发现:\n');
    
    % 检查工频干扰
    powerline_freqs = [50, 60];  % 可能的工作频率
    for f_pl = powerline_freqs
        idx_pl = abs(freq - f_pl) < 1;  % ±1Hz窗口
        if any(idx_pl)
            pl_energy_orig = sum(psd_orig(idx_pl));
            pl_energy_proc = sum(psd_proc(idx_pl));
            pl_reduction = 100 * (1 - pl_energy_proc/pl_energy_orig);
            
            if pl_reduction > 20
                fprintf('     • %.0fHz干扰抑制: %.1f%% (有效)\n', f_pl, pl_reduction);
            elseif pl_reduction > 0
                fprintf('     • %.0fHz干扰抑制: %.1f%% (部分有效)\n', f_pl, pl_reduction);
            else
                fprintf('     • %.0fHz干扰增强: %.1f%% (有问题)\n', f_pl, -pl_reduction);
            end
        end
    end
    
    % 检查心电主频变化
    [~, idx_max_orig] = max(psd_orig);
    [~, idx_max_proc] = max(psd_proc);
    
    main_freq_orig = freq(idx_max_orig);
    main_freq_proc = freq(idx_max_proc);
    
    fprintf('     • 主频变化: %.2fHz → %.2fHz\n', main_freq_orig, main_freq_proc);
    
    % 检查谱宽变化（QRS锐度）
    spectral_centroid_orig = sum(freq .* psd_orig) / sum(psd_orig);
    spectral_centroid_proc = sum(freq .* psd_proc) / sum(psd_proc);
    
    fprintf('     • 谱重心变化: %.2fHz → %.2fHz\n', ...
        spectral_centroid_orig, spectral_centroid_proc);
    
    if spectral_centroid_proc > spectral_centroid_orig + 2
        fprintf('        → 高频成分增加，可能增强了QRS\n');
    elseif spectral_centroid_proc < spectral_centroid_orig - 2
        fprintf('        → 低频成分增加，可能平滑了信号\n');
    end
end