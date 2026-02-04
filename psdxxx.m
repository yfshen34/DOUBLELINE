fs = 200;
x = Ser1;
fast_spacing_monitor(x, fs);

function fast_spacing_monitor(X, fs)
% FAST_SPACING_MONITOR (BPM 记录版)
%
% 功能：
%   1. 实时监测心率。
%   2. 保持原有的 PSD 核心算法不变。
%   3. 【新增】记录每个时间窗计算出的 BPM。
%   4. 程序结束后，数据保存到变量 'BPM_Log_Data'。
%
% 使用方法:
%   x = Ser1; 
%   fs = 200;
%   fast_spacing_monitor(x, fs);

    % ================= 用户配置区 =================
    WATCH_CH = 1;       % 设置观察通道
    WIN_SEC  = 10.0;    % 窗口长度
    STEP_SEC = 0.2;     % 刷新步长 (决定了 BPM 记录的密度)
    % =============================================
    
    if nargin < 2
        error('用法: fast_spacing_monitor(DataMatrix, fs)');
    end
    [num_samples, num_channels] = size(X);
    win_N  = round(WIN_SEC * fs);
    step_N = round(STEP_SEC * fs);
    
    % --- 预处理 ---
    fprintf('正在预处理...\n');
    Xf = bandpass(X, [1 45], fs); 
    
    h = init_gui(WATCH_CH);
    num_win = floor((num_samples - win_N) / step_N) + 1;
    ptr = 1;
    
    % === [新增] 初始化 BPM 记录容器 ===
    % 预分配内存：第一列是时间，第二列是 BPM
    % num_win 是总窗口数，这样预分配速度最快
    bpm_history = nan(num_win, 2); 
    
    fprintf('开始监测... BPM 数据将实时记录\n');
    
    % --- 主循环 ---
    for w = 1:num_win
        t_start = tic;
        if ~isvalid(h.fig), break; end
        
        idx_end = ptr + win_N - 1;
        if idx_end > num_samples, break; end
        
        % 获取当前窗口数据
        sig = Xf(ptr:idx_end, WATCH_CH);
        
        % === 调用核心算法 (逻辑完全不变) ===
        [bpm, pxx_dB, f_axis, pks_val, pks_locs] = run_smooth_core(sig, fs);
        
        % === [新增] 记录数据 ===
        current_time = (ptr - 1) / fs; % 当前窗口起始时间
        bpm_history(w, 1) = current_time;
        bpm_history(w, 2) = bpm;       % 如果算法返回 NaN，这里也是 NaN
        
        % --- 绘图 (保持不变) ---
        t_vec = (0:length(sig)-1)/fs;
        set(h.line_time, 'XData', t_vec, 'YData', sig);
        
        % 只显示 0-20Hz
        disp_idx = f_axis <= 20.0;
        f_disp = f_axis(disp_idx);
        p_disp = pxx_dB(disp_idx);
        
        if ~isempty(p_disp)
            max_p = max(p_disp);
            p_disp = p_disp - max_p;
            set(h.line_psd, 'XData', f_disp, 'YData', p_disp);
            
            if ~isempty(pks_locs)
                set(h.line_peaks, 'XData', pks_locs, 'YData', pks_val - max_p, 'Visible', 'on');
            else
                set(h.line_peaks, 'Visible', 'off');
            end
        end
        
        % 数值显示
        if ~isnan(bpm)
            h.txt_bpm.String = sprintf('%.0f', bpm);
            h.txt_bpm.ForegroundColor = [0 0.8 0];
            h.txt_status.String = sprintf('Rec: %.1fs | BPM: %.0f', current_time, bpm);
        else
            h.txt_bpm.String = '--';
            h.txt_bpm.ForegroundColor = [0.8 0 0];
            h.txt_status.String = 'Searching...';
        end
        
        drawnow limitrate;
        
        % % --- 时间控制 ---
        % t_cost = toc(t_start);
        % if t_cost < STEP_SEC
        %     pause(STEP_SEC - t_cost);
        % else
        %     pause(0.001);
        % end
        ptr = ptr + step_N;
    end
    
    % === [新增] 结束处理：剔除未使用的行并保存 ===
    % 如果中途关闭窗口，bpm_history 后面全是 NaN，这里做一个清理
    valid_rows = ~isnan(bpm_history(:,1)); % 时间戳有效的行
    final_log = bpm_history(valid_rows, :);
    
    assignin('base', 'BPM_Log_Data_0dB', final_log);
    
    fprintf('------------------------------------------------\n');
    fprintf('监测结束。\n');
    fprintf('BPM 历史数据已保存到变量: BPM_Log_Data\n');
    fprintf('格式: [时间(秒), 心率(BPM)]\n');
    fprintf('------------------------------------------------\n');
    
    % 顺便画个趋势图给用户看
    if ~isempty(final_log)
        figure('Name', 'BPM Trend', 'NumberTitle', 'off');
        plot(final_log(:,1), final_log(:,2), '.-', 'LineWidth', 1.5);
        xlabel('Time (s)'); ylabel('BPM');
        title('Heart Rate Trend'); grid on;
    end
end

% =========================================================================
%  核心算法 (完全未修改，原封不动)
% =========================================================================
function [bpm, pxx_dB, f_axis, matched_vals, matched_locs, final_score] = run_smooth_core_v2(x, fs)
    
    % --- 1. 光滑 Welch PSD ---
    seg_len = round(1.5 * fs); 
    if length(x) < seg_len, seg_len = length(x); end
    window = hamming(seg_len);
    noverlap = round(seg_len / 2);
    nfft = 65536; 
    
    [pxx, f] = pwelch(x, window, noverlap, nfft, fs);
    
    % 限制在 20Hz 以内
    mask = f >= 0.8 & f <= 20.0; 
    f_axis = f(mask);
    pxx_roi = pxx(mask);
    pxx_dB = 10*log10(pxx_roi + eps); 
    
    % --- 2. 极度宽松寻峰 ---
    global_max = max(pxx_dB);
    
    [all_pks_val, all_pks_loc] = findpeaks(pxx_dB, f_axis, ...
                                    'MinPeakHeight', global_max - 30, ... 
                                    'MinPeakProminence', 0.5, ...         
                                    'MinPeakDistance', 0.5);              
                                
    if length(all_pks_loc) < 2
        bpm = NaN; matched_vals=[]; matched_locs=[]; return;
    end
    
    % --- 3. 评分系统 ---
    candidate_bpms = 45:1:220; 
    scores = zeros(size(candidate_bpms));
    
    tolerance = 0.3; 
    
    for i = 1:length(candidate_bpms)
        f0 = candidate_bpms(i) / 60;
        
        harmonics = f0 * (1:15);
        harmonics = harmonics(harmonics <= 20);
        
        if isempty(harmonics), continue; end
        
        match_count = 0;
        energy_bonus = 0;     
        total_expected = length(harmonics); 
        
        for h = 1:total_expected
            target_f = harmonics(h);
            [min_dist, idx] = min(abs(all_pks_loc - target_f));
            
            if min_dist < tolerance
                match_count = match_count + 1;
                pk_energy = (all_pks_val(idx) - (global_max - 30)) / 30;
                energy_bonus = energy_bonus + max(0, pk_energy);
            end
        end
        
        hit_rate = match_count / total_expected;
        
        if hit_rate < 0.4 
            final_score = 0;
        else
            final_score = (hit_rate^2) * (match_count + energy_bonus); 
        end
        
        scores(i) = final_score;
    end
    
    % --- 4. 结果择优 ---
    [max_score, best_idx] = max(scores);
    final_score = max_score; % 返回最高得分作为通道质量指标
    
    if max_score < 0.5 
        bpm = NaN; 
    else
        bpm = candidate_bpms(best_idx);
    end
    
    % --- 5. 反向标记 ---
    best_f0 = bpm / 60;
    best_harmonics = best_f0 * (1:15);
    is_matched = false(size(all_pks_loc));
    
    for k = 1:length(all_pks_loc)
        if any(abs(all_pks_loc(k) - best_harmonics) < tolerance)
            is_matched(k) = true;
        end
    end
    
    matched_locs = all_pks_loc(is_matched);
    matched_vals = all_pks_val(is_matched);
end

% =========================================================================
%  GUI 初始化 (保持不变)
% =========================================================================
function h = init_gui(ch_idx)
    h.fig = figure('Name', 'BPM Logger', 'Color', 'w', ...
                   'NumberTitle', 'off', 'Position', [200, 200, 1000, 500], ...
                   'MenuBar', 'none', 'ToolBar', 'none');
    
    ax1 = subplot(1, 2, 1);
    h.line_time = plot(ax1, NaN, NaN, 'b');
    grid(ax1, 'on'); title(ax1, sprintf('Ch %d Time Signal', ch_idx));
    xlabel(ax1, 'Time (s)'); axis(ax1, 'tight');
    
    ax2 = subplot(1, 2, 2);
    h.line_psd = plot(ax2, NaN, NaN, 'k', 'LineWidth', 1.5); hold(ax2, 'on'); 
    h.line_peaks = plot(ax2, NaN, NaN, 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
    
    grid(ax2, 'on'); title(ax2, 'Smoothed PSD');
    xlabel(ax2, 'Freq (Hz)'); ylabel(ax2, 'dB');
    xlim(ax2, [0 20]); ylim(ax2, [-30 5]); 
    
    h.txt_bpm = uicontrol('Style', 'text', 'String', '--', ...
        'Units', 'normalized', 'Position', [0.45 0.80 0.1 0.15], ...
        'FontSize', 30, 'FontWeight', 'bold', 'BackgroundColor', 'w');
        
    h.txt_status = uicontrol('Style', 'text', 'String', 'Init...', ...
        'Units', 'normalized', 'Position', [0.45 0.75 0.1 0.05], ...
        'FontSize', 10, 'BackgroundColor', 'w');
end