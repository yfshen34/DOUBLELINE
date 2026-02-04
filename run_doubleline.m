
function [qrsF, offline_info , online_info , total_info] = run_doubleline(ECG, fs)

off_win = 10;      off_win_s = off_win * fs;
off_step = 20;     off_step_s = off_step * fs;
on_win  = 5;       on_win_s  = on_win  * fs;
on_step  = 0.5;    on_step_s  = on_step  * fs;

next_offline_start = off_step_s ;

% 一致性检测参数
CONSISTENCY_WINDOWS = 2;      % 需要几个连续窗口检测一致
MATCH_TOLERANCE = 0.05 * fs;  % 容差 (采样点)
MIN_QRS_INTERVAL = 0.3 * fs;  % 最小QRS间隔


% 1. 离线阶段统计
offline_info = struct();
offline_info.count = 0;
offline_info.durations = [];  % 每次离线耗时


% 2. 在线阶段统计
online_info = struct();
online_info.count = 0;
online_info.start_times = [];  % 窗口开始时间
online_info.durations = [];  % 每个窗口耗时
online_info.real_time_ratios = [];  % 窗口耗时/窗口间隔

% 3. 整体统计

total_info = struct();
total_info.qrs = 0;   %为了看全部的qrsF,所以归到total_info的类

total_info.total_data_duration = size(ECG,1 )/fs;
total_info.total_processing_time = 0;

N = size(ECG,1);
signal_total_time = N/fs;



t_now = 1;                 % 当前系统时间（样点）
off_flag = true;      % 是否允许离线
param_valid   = false;     % 当前参数是否有效
t_param_expire = inf;      % 参数失效时间

Qm = []; wm = []; Qf = []; wf = [];
qrsF = [];

% 缓冲区：存储最近窗口检测结果
window_buffer = {};  % 注意：这里应该是cell数组
max_buffer_size = 3;

offline_count = 0;
online_count = 0;

tic_total = tic;

while t_now <= N
    %% --------- 离线阶段 ---------

    if off_flag && (t_now + off_win_s - 1 <= N) 
        offline_count = offline_count + 1;
        fprintf('\n[离线阶段 %d] 开始 (时间: %.1f-%.1f秒)\n',offline_count, t_now/fs, (t_now+off_win_s-1)/fs);
        
        tic_offline = tic;
        idx_off = t_now : (t_now + off_win_s - 1);
        ECG_off = ECG(idx_off, :);


% 1. 执行ICA分离，得到所有源 S (n_samples × n_sources)
        [Qm, wm, ~, ~, source_info, S,A,W] = optimized_freq_ICA(ECG_off, fs);
        
        % ========== 核心调用：对每个ICA源计算胎心相似度评分 ==========
        n_sources = size(S, 2);
        fetal_scores = zeros(1, n_sources); % 存储每个源的胎心评分
        cfg = struct(); % 评分函数配置（可根据需求调整）
        cfg.f_hr_range = [1.5, 3.0]; % 胎心频率范围（90-180BPM）
        cfg.bp_ecg = [8, 40];        % ECG有效带宽
        cfg.env_lp = 5;              % 包络低通频率
        cfg.w_psd = 0.4; cfg.w_acf = 0.4; cfg.w_stab = 0.2; % 权重
        
        for i = 1:n_sources
            s_ica = S(:, i)'; % 评分函数要求输入是1×N，转置
            score = ICA_fECG_freq_score(s_ica, fs, cfg);
            fetal_scores(i) = score.total;
            
            % 记录每个源的详细评分（方便调试）
            source_info.fetal_score(i) = score.total;
            source_info.fetal_hr(i) = score.hr_bpm;
            source_info.fetal_f0(i) = score.f0;
        end
        
        maternal_candidate_idx = [];
        for i = 1:n_sources
            if source_info.fetal_hr(i) < 90 && source_info.fetal_score(i) < 0.1
                maternal_candidate_idx = [maternal_candidate_idx, i]; % 母心候选
            end
        end
        % 步骤2：仅排除明确的母心源（无候选则不排除）
        if ~isempty(maternal_candidate_idx)
            maternal_idx = maternal_candidate_idx(1);
            fetal_scores(maternal_idx) = 0; % 仅排除明确的母心源
        else
            maternal_idx = source_info.maternal_idx; % 无明确母心，沿用原判定
        end
        [max_score, fetal_idx] = max(fetal_scores);
        
        % 兜底：如果最高评分<0.1，说明无有效胎心源，沿用前一窗口的Qf/wf
        if max_score < 0.1 && offline_count > 1
            fprintf('  警告：当前离线窗口无有效胎心源，沿用前一窗口参数\n');
            % 不更新Qf/wf，保留上一轮的有效参数
        else
            Qf = A(:, fetal_idx);
            wf = W(fetal_idx, :);
        end
        
        % 4. 记录评分信息（用于在线验证）
        source_info.best_fetal_score = max_score;
        source_info.fetal_idx = fetal_idx;
        source_info.fetal_score_threshold = 0.3; % 评分≥0.3才认为可信
        
        % 打印离线筛选结果（调试）
        fprintf('  离线ICA源胎心评分：');
        for i = 1:n_sources
            fprintf('源%d=%.2f ', i, fetal_scores(i));
        end
        fprintf('\n  选中胎心源：%d（评分=%.2f），估计心率=%.1f BPM\n', ...
            fetal_idx, max_score, source_info.fetal_hr(fetal_idx));
        
        
        offline_duration = toc(tic_offline);
        % 记录离线处理时间
        offline_info.durations(end+1) = offline_duration;
        
        param_valid = true;
        off_flag = false;
        t_param_expire = t_now + off_win_s+off_step_s ;   % 参数失效时间点
        next_offline_start = t_now + off_step_s ;
        t_on_start = t_now + off_win_s ;  % 在线从离线结束后开始
        
        fprintf('  离线完成 (%.3f秒)，在线处理: %.1f-%.1f秒\n',offline_duration, t_on_start/fs, min(t_param_expire/fs, signal_total_time));
       
        % 重置在线缓冲区
%         window_buffer = {};
        if ~isempty(window_buffer)
            window_buffer = window_buffer(end);  % 保留最后一个
        end
    end

    %% --------- 在线阶段 ---------
    while param_valid && (t_on_start + on_win_s - 1 <= N) && (t_on_start < t_param_expire)
        online_count = online_count + 1;
       
        tic_online = tic;
        idx_on = t_on_start : (t_on_start + on_win_s - 1);
        ECG_on = ECG(idx_on, :);

        [qrsF_win, window_info] = online_process_block_debug(ECG_on, fs, Qm, wm, Qf, wf);
        
          % 方式1：如果online_process_block_debug返回分离的胎心分量 s_fetal
    if isfield(window_info, 's_fetal')
        s_fetal = window_info.s_fetal'; % 1×N格式
    else
        % 方式2：用解混矩阵wf计算当前窗口的胎心分量
        s_fetal = (wf * ECG_on')'; % 先解混，再转置为1×N
    end
    
    % 调用评分函数
    cfg = struct();
    cfg.f_hr_range = [1.5, 3.0];
    cfg.bp_ecg = [8, 40];
    cfg.env_lp = 5;
    online_score = ICA_fECG_freq_score(s_fetal, fs, cfg);
    
   % 替换原在线评分过滤逻辑
score_threshold = source_info.fetal_score_threshold;
window_info.fetal_score = online_score.total;
window_info.fetal_hr = online_score.hr_bpm;
window_info.is_reliable = (online_score.total >= score_threshold);

% 低评分QRS不清空，仅标记可信度（核心修改）
if ~window_info.is_reliable
    fprintf('  在线窗口%d：胎心评分=%.2f（<%.2f），标记为低可信度\n', ...
        online_count, online_score.total, score_threshold);
else
    fprintf('  在线窗口%d：胎心评分=%.2f，可信度高\n', ...
        online_count, online_score.total);
end
        
        online_duration = toc(tic_online);
        % 记录在线处理时间
        online_info.durations(end+1) = online_duration;
        online_info.real_time_ratios(end+1) = online_duration / on_step;
        online_info.start_times(end+1) = t_on_start/fs;
        
        if ~isempty(qrsF_win)
            qrsF_global = qrsF_win + t_on_start - 1;  
            
            % === 首个在线窗口强制输出（生理先验）===
            if online_count == 1 || isempty(window_buffer)
                qrsF = merge_qrs_detections(qrsF, qrsF_global, MIN_QRS_INTERVAL);
            end

            % 存储当前窗口检测结果
            window_data = struct();
            window_data.samples = qrsF_global;
            window_data.start_time = t_on_start;
            window_data.end_time = t_on_start + on_win_s ;
%             window_data.end_time = t_on_start + on_win_s - 1;
            window_data.id = online_count;
            
            % 添加到窗口缓冲区
            window_buffer{end+1} = window_data;
            
            % 保持缓冲区大小
            if length(window_buffer) > max_buffer_size
                window_buffer(1) = [];
            end
            
            % 判断是否是参数周期内的最后一个窗口
            is_last_window_in_param = false;
            next_window_start = t_on_start + on_step_s;
            if (next_window_start >= t_param_expire) || (next_window_start + on_win_s - 1 > N)
                is_last_window_in_param = true;
            end
            
            if is_last_window_in_param
                % ========== 最后一个窗口的特殊处理 ==========
                fprintf('  最后一个窗口%d [%.1f-%.1f秒]: ', ...
                    online_count, t_on_start/fs, (t_on_start+on_win_s-1)/fs);
                
                if length(window_buffer) >= 2
                    % 有前一个窗口：做简化的一致性检测
                    prev_window = window_buffer{end-1};
                    current_window = window_buffer{end};
                    
                    % 计算重叠区域
                    overlap_start = current_window.start_time;
                    overlap_end = prev_window.end_time;
                    
                    % 获取重叠区域内的检测
                    prev_overlap = prev_window.samples(...
                        prev_window.samples >= overlap_start & ...
                        prev_window.samples <= overlap_end);
                    
                    curr_overlap = current_window.samples(...
                        current_window.samples >= overlap_start & ...
                        current_window.samples <= overlap_end);
                    
                    % 一致性检测（简化版）
                    confirmed_in_overlap = [];
                    if ~isempty(prev_overlap) && ~isempty(curr_overlap)
                        for i = 1:length(curr_overlap)
                            qrs = curr_overlap(i);
                            matches = abs(prev_overlap - qrs) <= MATCH_TOLERANCE;
                            if any(matches)
                                % 一致确认
                                matched = prev_overlap(matches);
                                confirmed_in_overlap = [confirmed_in_overlap;round(mean([qrs; matched(1)]))];
                            end
                        end
                    end
                    
                    % === 参数周期最后一个在线窗：整窗强制确认 ===
                    all_confirmed = current_window.samples;
                    
                    if ~isempty(confirmed_in_overlap)
                        qrsF = merge_qrs_detections(qrsF, confirmed_in_overlap, MIN_QRS_INTERVAL);
                        fprintf('重叠区域确认%d个QRS\n', length(confirmed_in_overlap));
                    end
                    % 仅合并当前窗口的有效QRS（核心修改）
                    if ~isempty(current_window.samples)
                        qrsF = merge_qrs_detections(qrsF, current_window.samples, MIN_QRS_INTERVAL);
                        fprintf('参数末窗确认 %d 个 QRS\n', length(current_window.samples));
                    else
                        fprintf('参数末窗无QRS\n');
                    end

                    
                    % 合并所有确认的QRS
                    all_confirmed = [confirmed_in_overlap; qrsF];
                    if ~isempty(all_confirmed)
                        qrsF = merge_qrs_detections(qrsF, all_confirmed, MIN_QRS_INTERVAL);
                        fprintf('确认%d个QRS\n', length(all_confirmed));
                    else
                        fprintf('无确认QRS\n');
                    end
                else
                    % 只有一个窗口（第一个窗口）
                    if ~isempty(qrsF_global)
                        qrsF = merge_qrs_detections(qrsF, qrsF_global, MIN_QRS_INTERVAL);
                        fprintf('直接确认%d个QRS\n', length(qrsF_global));
                    else
                        fprintf('无QRS\n');
                    end
                end
            else
                % ========== 非最后一个窗口：正常一致性检测 ==========
                if length(window_buffer) >= CONSISTENCY_WINDOWS
                    new_confirmed_qrs = check_consistency(window_buffer, ...
                        CONSISTENCY_WINDOWS, MATCH_TOLERANCE);
                    if ~isempty(new_confirmed_qrs)
                        qrsF = merge_qrs_detections(qrsF, new_confirmed_qrs, MIN_QRS_INTERVAL);
                        if mod(online_count, 5) == 0
                            fprintf('  窗口%d: %d个一致QRS\n', online_count, length(new_confirmed_qrs));
                        end
                    end
                else
                    % 新增：单窗口有效QRS临时保留（标记为低可信度）
                    if ~isempty(qrsF_global) && window_info.is_reliable
                        qrsF = merge_qrs_detections(qrsF, qrsF_global, MIN_QRS_INTERVAL);
                        fprintf('  窗口%d: 单窗口有效QRS，临时保留%d个\n', online_count, length(qrsF_global));
                    end
                end 
            end
        end
        
        % 更新统计
        total_info.qrs = total_info.qrs + window_info.detected_qrs;
        
        % 在线滑窗推进
        t_on_start = t_on_start + on_step_s;
    end

    %% --------- 参数失效判断 ---------
   if param_valid && (t_on_start >= next_offline_start || t_on_start + on_win_s - 1 > next_offline_start)
%    if param_valid && (t_on_start >= next_offline_start )
    fprintf('\n[参数周期结束] 到达下一个离线开始时间: %.1f秒\n', next_offline_start/fs);
        
        % 处理缓冲区中剩余的数据（如果有的话）
        if length(window_buffer) >= 1
            fprintf('  处理剩余%d个窗口数据\n', length(window_buffer));
            
            % 对剩余窗口使用宽松的一致性检测
            if length(window_buffer) >= max(1, CONSISTENCY_WINDOWS-1)
                final_qrs = check_consistency(window_buffer, ...
                    max(1, CONSISTENCY_WINDOWS-1), MATCH_TOLERANCE * 1.5);  % 放宽容差
                
                if ~isempty(final_qrs)
                    qrsF = merge_qrs_detections(qrsF, final_qrs, MIN_QRS_INTERVAL);
                end
            end
        end
        
        param_valid = false;
        off_flag = true;
        t_now = next_offline_start ;
%         t_now = next_offline_start - on_win_s ;
%         t_now = next_offline_start - on_win_s -2*on_step_s;
        
%         t_now = max(t_now, 1);
        t_now = max(t_now, next_offline_start);
    else
        t_now = t_now + 1;  % 如果没有有效参数，缓慢推进
    end
end

%% ================= 最终清理 =================
% 排序和最终去重
qrsF = sort(unique(qrsF));
if ~isempty(qrsF)
    % 最终容差去重
    keep = true(size(qrsF));
    for i = 2:length(qrsF)
        if (qrsF(i) - qrsF(i-1)) < MIN_QRS_INTERVAL*0.8  % 使用更严格的阈值
            keep(i) = false;
        end
    end
    qrsF = qrsF(keep);
end

%% ================= 最终性能分析 =================
total_info.total_processing_time = toc(tic_total);
offline_info.count = offline_count;
online_info.count = online_count;
total_info.total_qrs = length(qrsF);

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
    total_info.avg_offline_time, off_win);
fprintf('最慢离线计算: %.3f秒\n', total_info.max_offline_time);

fprintf('\n--- 在线阶段 ---\n');
fprintf('在线处理窗口数: %d\n', online_info.count);
fprintf('平均在线处理时间: %.3f秒 (步长: %.3f秒)\n', total_info.avg_online_time, on_step);
fprintf('最慢在线窗口: %.3f秒\n', total_info.max_online_time);
fprintf('最快在线窗口: %.3f秒\n', total_info.min_online_time);
fprintf('在线处理时间标准差: %.3f秒\n', total_info.std_online_time);
fprintf('在线实时成功率: %.1f%%\n', total_info.online_real_time_success);

fprintf('\n\n=== 处理结果 ===\n');
fprintf('数据总时长: %.1f秒\n', total_info.total_data_duration);%这是数据集数据，长度已知，那如果是实时采集呢？
fprintf('处理时间: %.2f秒 (数据时长: %.1f秒)\n', total_info.total_processing_time, signal_total_time);
fprintf('检测到QRS数量: %d\n', length(qrsF));

if length(qrsF) > 1
    intervals = diff(qrsF)/fs;
    avg_interval = mean(intervals);
    hr_bpm = 60 / avg_interval;
    fprintf('平均心率: %.1f bpm\n', hr_bpm);
    fprintf('平均RR间隔: %.3f ± %.3f s\n', avg_interval, std(intervals));
    
    % 验证时间覆盖
    coverage_start = qrsF(1)/fs;
    coverage_end = qrsF(end)/fs;
    fprintf('覆盖时间: %.1f - %.1f 秒\n', coverage_start, coverage_end);
end

% 关键实时性判断
if total_info.avg_online_time <= on_step
    fprintf('\n✓ 结论: 满足实时性要求！\n');
    fprintf('   平均在线处理时间(%.3fs) <= 滑动步长(%.3fs)\n', ...
        total_info.avg_online_time, on_step);
else
    fprintf('\n⚠ 警告: 可能无法满足实时性要求\n');
    fprintf('   平均在线处理时间(%.3fs) > 滑动步长(%.3fs)\n', ...
        total_info.avg_online_time, on_step);
end
end
