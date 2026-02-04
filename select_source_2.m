function [best_idx, score_ranking, scores, hr_vals, valid_hr_flags] = select_source_2(Ser, fs, config, source_type)
    % 选择最佳心电源/筛选有效源子集【纯频域版+全维度防报错】
    % 彻底解决：horzcat维度不一致、cell2mat/cat标量向量混合报错
    % 核心逻辑：胎心110-160BPM黄金范围 + 心率簇≤10BPM + 纯频域评分（心率+谐波+谱熵）
    % 输入：Ser-ICA源矩阵, fs-采样率, config-配置, source_type-母心/胎心
    % 输出：best_idx-最优源索引, score_ranking-评分排名(行向量), scores-频域评分, hr_vals-心率, valid_hr_flags-心率有效标记

    n_sources = size(Ser, 2);
    % 初始化输出参数，严格非空+维度统一
    best_idx = 0;
    score_ranking = [];
    scores = zeros(n_sources, 1);
    hr_vals = zeros(n_sources, 1);
    valid_hr_flags = false(n_sources, 1);

    % 空源/单源特殊处理（直接生成行向量，避免后续维度问题）
    if n_sources == 0
        fprintf('警告：无输入源信号，直接返回空索引\n');
        return;
    elseif n_sources == 1
        best_idx = 1;
        score_ranking = [1]; % 强制行向量，非单独标量
        scores(1) = 1.0;
        hr_vals(1) = 0;
        valid_hr_flags(1) = false;
        return;
    end

    % 胎心临床核心约束（黄金心率+簇容差，母心无需）
    fetal_gold_min = 110;  % 胎心黄金心率下限（临床标准，优先级最高）
    fetal_gold_max = 160;  % 胎心黄金心率上限
    hr_cluster_tol = 10;   % 心率簇容差（簇内心率差值≤10 BPM）

    % 源类型差异化配置（母心/胎心频带+生理范围）
    if strcmpi(source_type, 'maternal')
        min_hr = config.min_maternal_hr;
        max_hr = config.max_maternal_hr;
        selection_str = '母心';
        freq_range = [0.5, 3.0];  % 母心频带：0.5-3.0Hz（30-180BPM）
    else
        min_hr = config.min_fetal_hr;
        max_hr = config.max_fetal_hr;
        selection_str = '胎心';
        freq_range = [1.0, 4.0];  % 胎心频带：1.0-4.0Hz（60-240BPM）
    end

    % 纯频域评分计算（仅保留：心率合理性+谐波结构+谱熵，无时域特征）
    for i = 1:n_sources
        source = Ser(:, i);
        spectral_score = 0; % 频域综合评分（直接作为最终评分）

        try
            % 预处理：去中心化，消除直流偏置（不影响频域特征）
            source_detrended = source - mean(source);
            if max(abs(source_detrended)) < realmin % 空信号/恒定信号，直接跳过
                scores(i) = 0;
                continue;
            end

            % Welch法计算功率谱密度（频域特征基础，抗噪声+高分辨率）
            nfft = min(4096, length(source_detrended)); % 限制FFT点数，平衡速度与分辨率
            [pxx, f] = pwelch(source_detrended, ...
                config.spectral_window, ...
                round(length(config.spectral_window) * config.spectral_overlap), ...
                nfft, fs);

            % 筛选有效频率范围，过滤无关噪声（仅保留心电对应频带）
            freq_mask = (f >= freq_range(1)) & (f <= freq_range(2));
            f_subset = f(freq_mask);
            pxx_subset = pxx(freq_mask);

            if ~isempty(pxx_subset) && max(pxx_subset) > 0
                % 检测功率谱主峰（心率对应频率，过滤小峰值+重叠峰）
                [pks, locs] = findpeaks(pxx_subset, ...
                    'MinPeakHeight', max(pxx_subset) * 0.2, ... % 至少为最大值20%，过滤噪声峰
                    'MinPeakDistance', 0.4); % 至少0.4Hz间隔，避免峰重叠（对应24BPM）

                if ~isempty(pks)
                    % 取功率谱最高峰，计算心率（Hz→BPM：×60）
                    [~, max_idx] = max(pks);
                    hr_hz = f_subset(locs(max_idx));
                    hr_bpm = hr_hz * 60;
                    hr_vals(i) = hr_bpm;
                    valid_hr_flags(i) = (hr_bpm >= min_hr && hr_bpm <= max_hr);

                    % 心率合理性评分（MATLAB原生if-else，无三元运算符，兼容所有版本）
                    if valid_hr_flags(i)
                        hr_score = 1.0; % 心率在生理范围，满分
                    elseif hr_bpm > 0
                        if hr_bpm < min_hr
                            hr_score = hr_bpm / min_hr;
                        else
                            hr_score = max_hr / hr_bpm;
                        end
                        hr_score = max(0.1, min(hr_score, 0.9)); % 限制评分范围，避免极端值
                    else
                        hr_score = 0; % 无有效心率，评分为0
                    end

                    % 谐波结构评分（心电核心特征：基波+2/3/4/5次谐波）
                    harmonic_score = compute_harmonic_score(pxx, f, hr_hz);
                    % 谱熵评分（心电为窄带信号，谱熵越低→分数越高，抗噪声）
                    spectral_entropy = compute_spectral_entropy(pxx_subset);
                    entropy_score = 1 - spectral_entropy;

                    % 纯频域综合评分（乘积融合，各特征均为正贡献，评分越高低噪声+越接近心电）
                    spectral_score = hr_score * harmonic_score * entropy_score;

                    % 调试信息（可通过config.debug控制，关闭则注释/设为false）
                    if isfield(config, 'debug') && config.debug
                        fprintf('源%d - HR: %.1f bpm, 谐波分: %.2f, 熵分: %.2f, 频域总评: %.3f\n', ...
                            i, hr_bpm, harmonic_score, entropy_score, spectral_score);
                    end
                end
            end
        catch ME
            % 异常处理：单个源分析错误不影响整体，评分为0
            fprintf('源%d频域分析错误: %s\n', i, ME.message);
            spectral_score = 0;
        end

        scores(i) = spectral_score;
    end

    % 核心：评分降序排名 + 强制行向量（从根源解决horzcat报错）
    [~, score_ranking] = sort(scores, 'descend');
    score_ranking = score_ranking(:)'; % 无论原维度，强制转为行向量
    [best_score, best_idx] = max(scores);

    % 胎心专属：黄金心率(110-160BPM)+心率簇(≤10BPM)双重校验（母心保持原逻辑）
    if strcmpi(source_type, 'fetal')
        % 步骤1：筛选黄金心率源（110-160BPM + 评分>0，临床最优范围）
        gold_hr_indices = find(hr_vals >= fetal_gold_min & hr_vals <= fetal_gold_max & scores > 0);
        
        if ~isempty(gold_hr_indices)
            fprintf('\n检测到%d个胎心黄金心率源(110-160BPM)，进入心率簇校验\n', length(gold_hr_indices));
            gold_hr_vals = hr_vals(gold_hr_indices);
            used = false(size(gold_hr_indices)); % 标记已聚类的源
            clusters = {};  % 簇存储格式：{源索引数组, 簇中心心率, 簇内最高评分(标量), 簇内最优源索引}

            % 步骤2：心率簇聚合（差值≤10BPM的源归为一个簇）
            for i = 1:length(gold_hr_indices)
                if ~used(i)
                    % 找到与当前源心率差值≤10BPM的所有未使用源
                    cluster_mask = abs(gold_hr_vals - gold_hr_vals(i)) <= hr_cluster_tol & ~used;
                    cluster_indices = gold_hr_indices(cluster_mask);
                    cluster_hr = mean(hr_vals(cluster_indices)); % 簇中心心率（平均值，更稳定）
                    
                    % 簇内最优源：频域评分最高（强制评分标量，避免向量）
                    [max_clu_score, max_clu_idx] = max(scores(cluster_indices));
                    max_clu_score = max_clu_score(1); % 核心修正1：强制标量，避免存储向量
                    cluster_best_idx = cluster_indices(max_clu_idx);
                    
                    % 存储簇信息（所有数据维度统一）
                    clusters{end+1} = {cluster_indices, cluster_hr, max_clu_score, cluster_best_idx};
                    used(cluster_mask) = true;
                end
            end

            % 步骤3：选择最优簇（核心修正2：直接生成数值数组，跳过cell2mat，无转换报错）
            if ~isempty(clusters)
                % 预分配数值数组，遍历提取簇最高评分（标量）
                cluster_max_scores = zeros(1, length(clusters));
                for c = 1:length(clusters)
                    cluster_max_scores(c) = clusters{c}{3}(1); % 强制取标量，避免维度问题
                end
                % 找到评分最高的簇，确定最优源
                [~, best_cluster_idx] = max(cluster_max_scores);
                best_cluster = clusters{best_cluster_idx};
                final_best_idx = best_cluster{4};
                best_idx = final_best_idx;
                best_score = best_cluster{3};

                % 打印簇校验结果，便于调试
                fprintf('心率簇校验完成：共%d个簇，最优簇中心心率%.1fBPM，选择簇内最优源%d(频域评分: %.3f)\n', ...
                    length(clusters), best_cluster{2}, best_idx, best_score);

                % 更新评分排名：最优源置首位（强制行向量，避免horzcat报错）
                if ~isempty(score_ranking)
                    score_ranking(score_ranking == best_idx) = []; % 删除原有索引
                    score_ranking = score_ranking(:)'; % 强制行向量
                    score_ranking = [best_idx, score_ranking]; % 标量+行向量，拼接合法
                else
                    score_ranking = [best_idx]; % 空值时直接生成行向量
                end
            end
        else
            fprintf('\n未检测到胎心黄金心率源(110-160BPM)，执行原有生理范围校验\n');
            % 无黄金心率源，回滚原生理范围校验（添加维度强制，避免报错）
            if ~valid_hr_flags(best_idx) && any(valid_hr_flags)
                valid_indices = find(valid_hr_flags);
                [~, idx_in_valid] = max(scores(valid_indices));
                best_idx = valid_indices(idx_in_valid);
                best_score = scores(best_idx);
                fprintf('改选生理范围内心率源%d (心率: %.0f bpm, 频域评分: %.3f)\n', ...
                    best_idx, hr_vals(best_idx), best_score);
                % 维度强制：更新排名
                if ~isempty(score_ranking)
                    score_ranking(score_ranking == best_idx) = [];
                    score_ranking = score_ranking(:)';
                    score_ranking = [best_idx, score_ranking];
                end
            end
        end
    else
        % 母心源：原有心率合理性校验（添加维度强制，统一逻辑）
        if ~valid_hr_flags(best_idx) && any(valid_hr_flags)
            fprintf('最佳源心率不合理(%.0f bpm)，尝试其他合理心率源\n', hr_vals(best_idx));
            valid_indices = find(valid_hr_flags);
            [~, idx_in_valid] = max(scores(valid_indices));
            best_idx = valid_indices(idx_in_valid);
            best_score = scores(best_idx);
            fprintf('改选源%d (心率: %.0f bpm, 频域评分: %.3f)\n', best_idx, hr_vals(best_idx), best_score);
            % 维度强制：更新排名
            if ~isempty(score_ranking)
                score_ranking(score_ranking == best_idx) = [];
                score_ranking = score_ranking(:)';
                score_ranking = [best_idx, score_ranking];
            end
        end
    end

    % 全0评分兜底：纯频域兜底（取有效频带内功率谱总和最大的源，避免无评分时筛选失效）
    if best_score == 0
        warning('所有源频域评分为0，使用有效频带功率谱总和兜底选择');
        best_psd = zeros(n_sources, 1);
        for i = 1:n_sources
            source_detrended = Ser(:,i) - mean(Ser(:,i));
            [pxx, f] = pwelch(source_detrended, config.spectral_window, ...
                round(length(config.spectral_window)*config.spectral_overlap), min(4096, length(source_detrended)), fs);
            freq_mask = (f >= freq_range(1)) & (f <= freq_range(2));
            best_psd(i) = sum(pxx(freq_mask)); % 有效频带功率谱总和
        end
        [~, best_idx] = max(best_psd);
        % 强制生成行向量排名，无维度问题
        if n_sources > 1
            score_ranking = [best_idx, setdiff(1:n_sources, best_idx)];
        else
            score_ranking = [best_idx];
        end
        score_ranking = score_ranking(:)';
        scores(best_idx) = 0.5; % 给兜底源赋基础分，避免后续评分全0
    else
        % 输出最终选择结果，添加心率异常警告（贴合临床）
        fprintf('\n最终选择源%d作为%s (频域总评: %.3f', best_idx, selection_str, best_score);
        if hr_vals(best_idx) > 0
            fprintf(', 心率: %.0f bpm', hr_vals(best_idx));
            % 警告逻辑：胎心按黄金范围，母心按配置范围
            if strcmpi(source_type, 'fetal')
                if hr_vals(best_idx) < fetal_gold_min || hr_vals(best_idx) > fetal_gold_max
                    warning('胎心偏离临床黄金心率范围(110-160BPM): %.0f bpm', hr_vals(best_idx));
                end
            else
                if hr_vals(best_idx) < min_hr || hr_vals(best_idx) > max_hr
                    warning('母心心率超出配置生理范围: %.0f bpm', hr_vals(best_idx));
                end
            end
        end
        fprintf(')\n');
    end
end

% ---------------------- 以下辅助函数保持不变，无需修改 ----------------------
function entropy = compute_spectral_entropy(pxx)
    % 计算归一化功率谱的谱熵：窄带信号（心电）熵低，宽带噪声熵高
    pxx_normalized = pxx / sum(pxx);
    pxx_normalized(pxx_normalized == 0) = realmin; % 避免log(0)数学错误
    entropy = -sum(pxx_normalized .* log(pxx_normalized)) / log(length(pxx));
end

function harmonic_score = compute_harmonic_score(pxx, f, fundamental_freq)
    % 计算心电信号谐波结构评分：基波+2/3/4/5次谐波为心电核心特征，谐波越完整分数越高
    if fundamental_freq <= 0 || fundamental_freq > 5  % 频率>5Hz对应心率>300BPM，超出生理范围
        harmonic_score = 0.3; % 基础低分
        return;
    end
    max_harmonic_freq = min(40, f(end)); % 心电谐波最高不超过40Hz，过滤高频噪声
    n_harmonics = min(5, floor(max_harmonic_freq / fundamental_freq)); % 最多计算5次谐波
    if n_harmonics < 2 % 无谐波（仅基波），非典型心电信号
        harmonic_score = 0.5; % 中等基础分
        return;
    end
    harmonic_ratios = zeros(1, n_harmonics-1); % 存储各次谐波与基波的幅值比
    for h = 2:n_harmonics
        harmonic_freq = fundamental_freq * h; % 第h次谐波频率
        freq_tolerance = min(0.5, fundamental_freq * 0.2); % 20%频率容差，适配心率微小波动
        % 找到谐波频率附近的功率谱索引
        idx_range = find(f >= harmonic_freq - freq_tolerance & f <= harmonic_freq + freq_tolerance);
        if ~isempty(idx_range)
            harmonic_peak = max(pxx(idx_range)); % 谐波峰值
            % 找到基波频率附近的功率谱索引
            fund_idx = find(f >= fundamental_freq - freq_tolerance & f <= fundamental_freq + freq_tolerance);
            if ~isempty(fund_idx)
                fundamental_peak = max(pxx(fund_idx)); % 基波峰值
                if fundamental_peak > 0
                    harmonic_ratios(h-1) = harmonic_peak / fundamental_peak; % 谐波/基波幅值比
                end
            end
        end
    end
    valid_harmonics = harmonic_ratios > 0.1; % 有效谐波：幅值至少为基波的10%
    harmonic_score = 0.3 + 0.7 * (sum(valid_harmonics) / (n_harmonics-1)); % 评分归一化到0.3-1.0
end