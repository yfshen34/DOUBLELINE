function new_confirmed = check_consistency_for_method(window_buffer, win_num, tol, field_name)
    % 输入：window_buffer-存储结构体的cell数组，win_num-检验窗口数，tol-匹配容差（采样点），field_name-结构体字段名（samples_f/samples_cf）
    % 输出：new_confirmed-多窗口一致性确认的QRS位置（采样点，去重后）
    new_confirmed = [];
    % 鲁棒性：检验窗口数不足，直接返回空
    if length(window_buffer) < win_num
        return;
    end
    
    % 步骤1：提取最后win_num个窗口（cell数组）
    check_wins = window_buffer(end-win_num+1:end);
    % 步骤2：汇总所有窗口的有效QRS（修复cell遍历，仅保留非空QRS）
    all_qrs = [];
    for w_idx = 1:length(check_wins)
        % 核心修复1：用{}索引提取cell中的实际结构体（解决点索引报错）
        win_struct = check_wins{w_idx};
        % 鲁棒性：提取当前窗口的QRS，仅保留非空数据
        curr_qrs = win_struct.(field_name);
        if ~isempty(curr_qrs)
            all_qrs = [all_qrs; curr_qrs];
        end
    end
    
    % 鲁棒性：无有效QRS，直接返回空
    if isempty(all_qrs)
        return;
    end
    
    % 步骤3：多窗口一致性匹配（修复原逻辑漏洞，按窗口维度统计匹配数）
    all_qrs = sort(all_qrs);
    match_flag = false(size(all_qrs)); % 标记是否满足一致性要求
    for i = 1:length(all_qrs)
        q = all_qrs(i);
        % 核心修复2：按「窗口维度」统计匹配数（原逻辑按全局QRS统计，错误）
        match_window_count = 0; % 记录：有多少个窗口包含该QRS的匹配值
        for w_idx = 1:length(check_wins)
            win_struct = check_wins{w_idx};
            win_qrs = win_struct.(field_name);
            if ~isempty(win_qrs)
                % 该窗口中存在容差内的匹配值，窗口计数+1
                if any(abs(win_qrs - q) <= tol)
                    match_window_count = match_window_count + 1;
                end
            end
        end
        % 满足一致性：匹配窗口数 ≥ 要求的检验窗口数
        if match_window_count >= win_num
            match_flag(i) = true;
        end
    end
    
    % 步骤4：提取确认的QRS并去重（最终结果）
    new_confirmed = all_qrs(match_flag);
    new_confirmed = unique(new_confirmed);
end