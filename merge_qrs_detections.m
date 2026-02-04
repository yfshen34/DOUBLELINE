
function merged_qrs = merge_qrs_detections(existing_qrs, new_qrs, min_interval)
% 将新检测的QRS合并到现有序列中

if isempty(existing_qrs)
    merged_qrs = new_qrs(:);
    return;
end

if isempty(new_qrs)
    merged_qrs = existing_qrs(:);
    return;
end

% 合并所有QRS
all_qrs = sort([existing_qrs(:); new_qrs(:)]);

% 去重（基于最小间隔）
keep = true(size(all_qrs));
for i = 2:length(all_qrs)
    if (all_qrs(i) - all_qrs(i-1)) < min_interval
        % 选择更接近平均位置的那个（或者可以选择保留已有的）
        keep(i) = false;
    end
end

merged_qrs = all_qrs(keep);
end
