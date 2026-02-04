
function confirmed_qrs = check_consistency(window_cells, n_required, tolerance)
% 检查连续窗口中的一致性检测
% window_cells: 包含窗口数据的cell数组
% n_required: 需要几个窗口检测一致
% tolerance: 匹配容差（采样点）

if length(window_cells) < n_required
    confirmed_qrs = [];
    return;
end

% 取最近的n_required个窗口
recent_windows = window_cells(end-n_required+1:end);

% 获取所有检测点
all_detections = [];
window_ids = [];
for i = 1:length(recent_windows)
    detections = recent_windows{i}.samples;
    if ~isempty(detections)
        all_detections = [all_detections; detections(:)];
        window_ids = [window_ids; i * ones(length(detections), 1)];
    end
end

if isempty(all_detections)
    confirmed_qrs = [];
    return;
end

% 按时间排序
[all_detections, sort_idx] = sort(all_detections);
window_ids = window_ids(sort_idx);

confirmed_qrs = [];
current_group = [];
current_windows = [];

i = 1;
while i <= length(all_detections)
    % 找到当前点附近的所有检测（在容差范围内）
    group_start = i;
    while i <= length(all_detections) && ...
          (all_detections(i) - all_detections(group_start)) <= tolerance
        current_group = [current_group; all_detections(i)];
        current_windows = [current_windows; window_ids(i)];
        i = i + 1;
    end
    
    % 如果这个组中的检测来自足够多不同的窗口
    unique_windows = unique(current_windows);
    if length(unique_windows) >= n_required
        % 取中位数作为最终位置
        confirmed_qrs = [confirmed_qrs; median(current_group)];
    end
    
    % 重置组
    current_group = [];
    current_windows = [];
end

% 对确认的QRS进行去重（容差内）
if ~isempty(confirmed_qrs)
    confirmed_qrs = sort(confirmed_qrs);
    keep = true(size(confirmed_qrs));
    for j = 2:length(confirmed_qrs)
        if (confirmed_qrs(j) - confirmed_qrs(j-1)) <= tolerance
            keep(j) = false;
        end
    end
    confirmed_qrs = confirmed_qrs(keep);
end
end
