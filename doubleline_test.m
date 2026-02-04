function [qrsF_f, qrsF_cf, offline_info, online_info, total_info] = doubleline_test(ECG, fs,off_win,off_step,on_win,on_step)
% ================= 1. 核心配置 =================
    config = struct();
    config.min_maternal_hr = 50;
    config.max_maternal_hr = 100;
    config.min_fetal_hr = 100;
    config.max_fetal_hr = 180;
    config.spectral_window = hamming(round(2*fs));
    config.spectral_overlap = 0.5;
    config.debug = true;
    
    CONSISTENCY_WINDOWS = 2;
    MATCH_TOLERANCE = 0.05 * fs;
    MIN_QRS_INTERVAL = 0.3 * fs;
    
    % 1. 离线阶段统计
    offline_info = struct();
    offline_info.count = 0;
    offline_info.durations = [];
    
    % 2. 在线阶段统计
    online_info = struct();
    online_info.count = 0;
    online_info.start_times = [];
    online_info.durations = [];
    online_info.real_time_ratios = [];
    % [新增] 用于存储 PSD 结果
    online_info.estimated_bpms = [];
    online_info.max_scores = [];
    
    % 3. 整体统计
    total_info = struct();
    total_info.qrs_f = 0;
    total_info.qrs_cf = 0;
    total_info.total_data_duration = size(ECG,1)/fs;
    total_info.total_processing_time = 0;
    
    % [新增] 初始化拼接矩阵容器 (先置空，第一次离线后分配)
    total_info.Se_f_full = [];
    total_info.Se_cf_full = [];
    total_info.Best_Se_f_trace = zeros(1, size(ECG, 1)); % 最优单通道拼接
    
    N = size(ECG,1);
    signal_total_time = N/fs;
    
    t_now = 1;
    off_flag = true;
    param_valid = false;
    t_param_expire = inf;
    next_offline_start = off_step; % 初始值
    
    Qm = []; wm = []; Qf = []; wf = [];
    qrsF_f = []; qrsF_cf = [];
    window_buffer = {};
    max_buffer_size = 3;
    
    offline_count = 0;
    online_count = 0;
    
    tic_total = tic;
    is_initialized = false;
    
    % [修复] 显式初始化 t_on_start，防止未定义报错
    t_on_start = 1; 

while t_now <= N
    %% --------- 离线阶段 (修正版) ---------
    if off_flag && (t_now + off_win - 1 <= N) 
        offline_count = offline_count + 1;
        fprintf('\n[离线阶段 %d] 开始 (时间: %.1f-%.1f秒)\n',offline_count, t_now/fs, (t_now+off_win-1)/fs);
        
        tic_offline = tic;
        % 提取离线数据
        ECG_off = ECG(t_now : (t_now + off_win - 1), :);
        % 运行离线算法
        [Qm, wm, Qf, wf, wt, Ser, yt1] = offline_test(ECG_off, fs);
        
        % --- [核心修复] Ser 拼接逻辑 ---
        % 1. 转置 Ser: 从 [Time x Channel] 变为 [Channel x Time]
        Ser_trans = Ser'; 
        [n_ch_ser, ~] = size(Ser_trans);
        
        % 2. 延迟初始化全局存储容器
        if ~is_initialized
            total_samples = size(ECG, 1);
            
            % 初始化 Se_f 和 Se_cf 的存储 (保持原样)
            total_info.Se_f_full  = zeros(size(wf, 1), total_samples);
            total_info.Se_cf_full = zeros(size(wt, 1), total_samples);
            
            % [新增] 初始化离线 Ser 存储矩阵 [Channel x Time]
            total_info.Ser_offline_full = zeros(n_ch_ser, total_samples);
            
            is_initialized = true;
        end
        
        % 3. 动态扩展维度 (防止不同离线批次算出的通道数不一致)
        if n_ch_ser > size(total_info.Ser_offline_full, 1)
            total_info.Ser_offline_full(n_ch_ser, 1) = 0; % 自动补零扩展行数
        end
        
        % 4. 执行拼接 (覆盖写入)
        idx_range_off = t_now : (t_now + off_win - 1);
        
        % 赋值: 左侧[n_ch, time_len] = 右侧[n_ch, time_len]
        total_info.Ser_offline_full(1:n_ch_ser, idx_range_off) = Ser_trans;
        % -------------------------------------
        
        offline_duration = toc(tic_offline);
        offline_info.durations(end+1) = offline_duration;
        
        param_valid = true;
        off_flag = false;
        t_param_expire = t_now + off_win + off_step;   % 参数失效时间点
        next_offline_start = t_now + off_step;
        t_on_start = t_now + off_win;  % 更新在线起始点
        
        % [关键] 重置在线拼接状态指针
        online_count_in_cycle = 0; 
        global_write_cursor = t_on_start; 
        
        window_buffer = {};
    end

   %% --------- 在线阶段 ---------
    while param_valid && (t_on_start + on_win - 1 <= N) && (t_on_start < t_param_expire)
        online_count = online_count + 1;
        tic_online = tic;
        
        ECG_on = ECG(t_on_start : (t_on_start + on_win - 1), :);
        [qrsF_win_f, qrsF_win_cf, window_info] = online_test(ECG_on, fs, Qm, wm, Qf, wf, wt);
        
        % --- [核心修复] 信号拼接逻辑 ---
        
        % 1. 定义全局写入范围 (你的逻辑: 偏移500点)
        % 长度 = on_step (例如 100)
        idx_range = t_on_start+500 : (t_on_start + on_step + 499);
        
        % 2. 定义局部提取范围 (对应右侧数据的切片索引)
        % t_on_start 对应窗口的第 1 个点
        % t_on_start + 500 对应窗口的第 501 个点
        local_start = 501; 
        local_len = length(idx_range); % 长度必须与左侧 idx_range 一致
        local_end = local_start + local_len - 1;
        
        % 获取当前窗口信号
        curr_Se_f = window_info.Se_f_raw';   % [Channels x 1000]
        curr_Se_cf = window_info.Se_cf_raw';
        
        % --- 赋值修复：右侧加上 (:, local_start:local_end) ---
        
        % 3. 处理 Se_f
        if size(curr_Se_f, 1) > size(total_info.Se_f_full, 1)
            total_info.Se_f_full(size(curr_Se_f, 1), 1) = 0; 
        end
        % [修复点] 右边加上切片，确保左右两边宽度一致
        total_info.Se_f_full(1:size(curr_Se_f, 1), idx_range) = curr_Se_f(:, local_start:local_end);
        
        % 4. 处理 Se_cf
        if size(curr_Se_cf, 1) > size(total_info.Se_cf_full, 1)
            total_info.Se_cf_full(size(curr_Se_cf, 1), 1) = 0; 
        end
        % [修复点] 右边加上切片
        total_info.Se_cf_full(1:size(curr_Se_cf, 1), idx_range) = curr_Se_cf(:, local_start:local_end);
        
        % 5. 处理最优单通道
        best_ch_idx = window_info.best_ch;
        % [修复点] 右边加上切片
        total_info.Best_Se_f_trace(idx_range) = curr_Se_f(best_ch_idx, local_start:local_end);
        
        % 6. 存储数值结果
        online_info.estimated_bpms(end+1) = window_info.est_bpm;
        online_info.max_scores(end+1)     = window_info.max_score;
        
        % ... (后续代码保持不变) ...
        
        % 下面是原本的 QRS 处理逻辑 (基本保持不变)
        if ~isempty(qrsF_win_f), qrsF_global_f = qrsF_win_f + t_on_start - 1; else, qrsF_global_f = []; end
        if ~isempty(qrsF_win_cf), qrsF_global_cf = qrsF_win_cf + t_on_start - 1; else, qrsF_global_cf = []; end
        
        if ~isempty(qrsF_global_f) || ~isempty(qrsF_global_cf)
            window_data = struct();
            window_data.samples_f = qrsF_global_f;
            window_data.samples_cf = qrsF_global_cf;
            window_data.start_time = t_on_start;
            window_data.end_time = t_on_start + on_win - 1;
            window_data.id = online_count;
            window_buffer{end+1} = window_data;
            if length(window_buffer) > max_buffer_size, window_buffer(1) = []; end
            
            online_duration = toc(tic_online);
            online_info.durations(end+1) = online_duration;
            online_info.real_time_ratios(end+1) = online_duration / on_step;
            online_info.start_times(end+1) = t_on_start/fs;
            
            if online_count == 1 || isempty(window_buffer)
                if ~isempty(qrsF_global_f), qrsF_f = merge_qrs_detections(qrsF_f, qrsF_global_f, MIN_QRS_INTERVAL); end
                if ~isempty(qrsF_global_cf), qrsF_cf = merge_qrs_detections(qrsF_cf, qrsF_global_cf, MIN_QRS_INTERVAL); end
            end
            
            next_window_start = t_on_start + on_step;
            is_last_window_in_param = (next_window_start >= t_param_expire) || (next_window_start + on_win - 1 > N);
            
            if is_last_window_in_param
                if length(window_buffer) >= 2
                    prev_win = window_buffer{end-1};
                    curr_win = window_buffer{end};
                    overlap_start = curr_win.start_time;
                    overlap_end = prev_win.end_time;
                    
                    confirmed_f = [];
                    if ~isempty(prev_win) && ~isempty(curr_win) && ~isempty(prev_win.samples_f) && ~isempty(curr_win.samples_f)
                        prev_f = prev_win.samples_f(prev_win.samples_f >= overlap_start & prev_win.samples_f <= overlap_end);
                        curr_f = curr_win.samples_f(curr_win.samples_f >= overlap_start & curr_win.samples_f <= overlap_end);
                        prev_f = reshape(prev_f, [], 1);
                        curr_f = reshape(curr_f, [], 1);
                        if ~isempty(prev_f) && ~isempty(curr_f)
                            for i = 1:length(curr_f)
                                q = curr_f(i);
                                if any(abs(prev_f - q) <= MATCH_TOLERANCE)
                                    match_f_vals = reshape(prev_f(abs(prev_f - q) <= MATCH_TOLERANCE), [], 1);
                                    if ~isempty(match_f_vals)
                                        confirmed_f = [confirmed_f; round(mean([q; match_f_vals(1)]))];
                                    end
                                end
                            end
                        end
                    end
                else
                    if ~isempty(qrsF_global_f), qrsF_f = merge_qrs_detections(qrsF_f, qrsF_global_f, MIN_QRS_INTERVAL); end
                    if ~isempty(qrsF_global_cf), qrsF_cf = merge_qrs_detections(qrsF_cf, qrsF_global_cf, MIN_QRS_INTERVAL); end
                end
            else
                if length(window_buffer) >= CONSISTENCY_WINDOWS
                    new_f = check_consistency_for_method(window_buffer, CONSISTENCY_WINDOWS, MATCH_TOLERANCE, 'samples_f');
                    if ~isempty(new_f), qrsF_f = merge_qrs_detections(qrsF_f, new_f, MIN_QRS_INTERVAL); end
                    
                    new_cf = check_consistency_for_method(window_buffer, CONSISTENCY_WINDOWS, MATCH_TOLERANCE, 'samples_cf');
                    if ~isempty(new_cf), qrsF_cf = merge_qrs_detections(qrsF_cf, new_cf, MIN_QRS_INTERVAL); end
                else
                    if ~isempty(qrsF_global_f), qrsF_f = merge_qrs_detections(qrsF_f, qrsF_global_f, MIN_QRS_INTERVAL); end
                    if ~isempty(qrsF_global_cf), qrsF_cf = merge_qrs_detections(qrsF_cf, qrsF_global_cf, MIN_QRS_INTERVAL); end
                end
            end
        end
        
        total_info.qrs_f = total_info.qrs_f + window_info.detected_qrs_f;
        total_info.qrs_cf = total_info.qrs_cf + window_info.detected_qrs_cf;
        
        t_on_start = t_on_start + on_step;
    end
    
    %% --------- 参数失效判断 ---------
    if param_valid && (t_on_start >= next_offline_start || t_on_start + on_win - 1 > next_offline_start)
        fprintf('\n[参数周期结束] 到达下一个离线开始时间\n');
        % 处理缓冲区中剩余的数据
        if length(window_buffer) >= 1
            if length(window_buffer) >= max(1, CONSISTENCY_WINDOWS-1)
                final_f = check_consistency_for_method(window_buffer, max(1, CONSISTENCY_WINDOWS-1), MATCH_TOLERANCE*1.5, 'samples_f');
                if ~isempty(final_f), qrsF_f = merge_qrs_detections(qrsF_f, final_f, MIN_QRS_INTERVAL); end
                
                final_cf = check_consistency_for_method(window_buffer, max(1, CONSISTENCY_WINDOWS-1), MATCH_TOLERANCE*1.5, 'samples_cf');
                if ~isempty(final_cf), qrsF_cf = merge_qrs_detections(qrsF_cf, final_cf, MIN_QRS_INTERVAL); end
            else
                last_win = window_buffer{end};
                if ~isempty(last_win.samples_f), qrsF_f = merge_qrs_detections(qrsF_f, last_win.samples_f, MIN_QRS_INTERVAL); end
                if ~isempty(last_win.samples_cf), qrsF_cf = merge_qrs_detections(qrsF_cf, last_win.samples_cf, MIN_QRS_INTERVAL); end
            end
        end
        param_valid = false;
        off_flag = true;
        t_now = max(next_offline_start, 1);
    else
        t_now = t_now + 1;
    end
end

%% ================= 最终清理：双方法分别排序去重 =================
% 方法1最终去重
qrsF_f = sort(unique(qrsF_f));
if ~isempty(qrsF_f)
    keep = true(size(qrsF_f));
    for i = 2:length(qrsF_f)
        if (qrsF_f(i) - qrsF_f(i-1)) < MIN_QRS_INTERVAL*0.8
            keep(i) = false;
        end
    end
    qrsF_f = qrsF_f(keep);
end
% 方法2最终去重
qrsF_cf = sort(unique(qrsF_cf));
if ~isempty(qrsF_cf)
    keep = true(size(qrsF_cf));
    for i = 2:length(qrsF_cf)
        if (qrsF_cf(i) - qrsF_cf(i-1)) < MIN_QRS_INTERVAL*0.8
            keep(i) = false;
        end
    end
    qrsF_cf = qrsF_cf(keep);
end
%% ================= 最终性能分析 =================
total_info.total_processing_time = toc(tic_total);
offline_info.count = offline_count;
online_info.count = online_count;
total_info.total_qrs_f = length(qrsF_f);
total_info.total_qrs_cf = length(qrsF_cf);

% 计算关键性能指标
if ~isempty(offline_info.durations)
    total_info.avg_offline_time = mean(offline_info.durations);
    total_info.max_offline_time = max(offline_info.durations);
else
    total_info.avg_offline_time = 0;
    total_info.max_offline_time = 0;
end

if ~isempty(online_info.durations)
    total_info.avg_online_time = mean(online_info.durations);
    total_info.std_online_time = std(online_info.durations);
    total_info.max_online_time = max(online_info.durations);
    total_info.min_online_time = min(online_info.durations);
else
    total_info.avg_online_time = 0;
    total_info.std_online_time = 0;
    total_info.max_online_time = 0;
    total_info.min_online_time = 0;
end

% 为了统计在线的窗是不是都实时
if ~isempty(online_info.real_time_ratios)
    total_info.online_real_time_success = ...
        sum(online_info.real_time_ratios <= 1.0) / length(online_info.real_time_ratios) * 100;
else
    total_info.online_real_time_success = 100;
end
% 
% total_info.real_time_factor = ...
%     total_info.total_processing_time / total_info.total_data_duration;

%% ================= 显示性能报告 =================
fprintf('\n--- 离线阶段 ---\n');
fprintf('离线计算次数: %d\n', offline_info.count);
fprintf('平均离线计算时间: %.3f秒 (窗口: %.0f秒)\n', ...
    total_info.avg_offline_time, off_win/fs);
fprintf('最慢离线计算: %.3f秒\n', total_info.max_offline_time);

fprintf('\n--- 在线阶段 ---\n');
fprintf('在线处理窗口数: %d\n', online_info.count);
fprintf('平均在线处理时间: %.3f秒 (步长: %.3f秒)\n', total_info.avg_online_time, on_step/fs);
fprintf('最慢在线窗口: %.3f秒\n', total_info.max_online_time);
fprintf('最快在线窗口: %.3f秒\n', total_info.min_online_time);
fprintf('在线处理时间标准差: %.3f秒\n', total_info.std_online_time);
fprintf('在线实时成功率: %.1f%%\n', total_info.online_real_time_success);

fprintf('\n\n=== 处理结果 ===\n');
fprintf('数据总时长: %.1f秒\n', total_info.total_data_duration);%这是数据集数据，长度已知，那如果是实时采集呢？
fprintf('处理时间: %.2f秒 (数据时长: %.1f秒)\n', total_info.total_processing_time, signal_total_time);
fprintf('无/有cfica时检测到QRS数量: %d, %d\n', total_info.total_qrs_f,total_info.total_qrs_cf);

if total_info.total_qrs_f > 1
    intervals = diff(qrsF_f)/fs;
    avg_interval = mean(intervals);
    fhr_f = 60 / avg_interval;
    fprintf('无cfica平均心率: %.1f bpm\n', fhr_f);
    fprintf('平均RR间隔: %.3f ± %.3f s\n', avg_interval, std(intervals));
    
    % 验证时间覆盖
    coverage_start = qrsF_f(1)/fs;
    coverage_end = qrsF_f(end)/fs;
    fprintf('覆盖时间: %.1f - %.1f 秒\n', coverage_start, coverage_end);
end

if total_info.total_qrs_cf > 1
    intervals = diff(qrsF_cf)/fs;
    avg_interval = mean(intervals);
    fhr_cf = 60 / avg_interval;
    fprintf('有cfica平均心率: %.1f bpm\n', fhr_cf);
    fprintf('平均RR间隔: %.3f ± %.3f s\n', avg_interval, std(intervals));
    
    % 验证时间覆盖
    coverage_start = qrsF_cf(1)/fs;
    coverage_end = qrsF_cf(end)/fs;
    fprintf('覆盖时间: %.1f - %.1f 秒\n', coverage_start, coverage_end);
end


end
