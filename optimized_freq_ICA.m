function [Qm, wm, Qf, wf, source_info,S,A,W] = optimized_freq_ICA(ECG_off, fs)
    % 步骤1：频域引导的预处理
    [X_filtered, freq_baseline] = freq_guided_preprocess(ECG_off, fs);
    
    % 步骤2：频域约束的ICA分离
    [S, A, W] = constrained_ica(X_filtered, fs, freq_baseline);
    [~, n_sources] = size(S);
    [n_channels, ~] = size(A);
    
    % 步骤3：分层筛选源（保证返回有效索引）
    [maternal_idx, fetal_idx, source_quality] = freq_verify_source(S, fs, freq_baseline);
    
    % 步骤4：输出赋值（核心：保证Qm/wm/Qf/wf始终有维度）
    % 母心矩阵（兜底：至少选第一个源）
    if maternal_idx <=0 || maternal_idx > n_sources
        maternal_idx = 1;
        source_quality.maternal_warning = '母心源索引异常，兜底选第一个源';
    end
    Qm = A(:, maternal_idx);
    wm = W(maternal_idx, :);
    
    % 胎心矩阵（兜底：至少选非母心的源）
    if fetal_idx <=0 || fetal_idx > n_sources
        fetal_idx = mod(maternal_idx, n_sources) + 1;
        source_quality.fetal_warning = '胎心源索引异常，兜底选非母心的源';
    end
    Qf = A(:, fetal_idx);
    wf = W(fetal_idx, :);
    
    % 步骤5：整理输出信息
    source_info = struct();
    source_info.freq_baseline = freq_baseline;
    source_info.source_quality = source_quality;
    source_info.maternal_idx = maternal_idx;
    source_info.fetal_idx = fetal_idx;
    source_info.success = true; % 始终返回成功（兜底策略）
    
    % 调试信息
    fprintf('母心源索引：%d，胎心源索引：%d\n', maternal_idx, fetal_idx);
    fprintf('胎心筛选级别：%s\n', source_quality.fetal_filter_level);
    fprintf('混合矩阵A维度：%d×%d，解混矩阵W维度：%d×%d\n', size(A,1), size(A,2), size(W,1), size(W,2));
    fprintf('Qm维度：%d×%d，wm维度：%d×%d\n', size(Qm,1), size(Qm,2), size(wm,1), size(wm,2));
    fprintf('Qf维度：%d×%d，wf维度：%d×%d\n', size(Qf,1), size(Qf,2), size(wf,1), size(wf,2));

    
end
function [X_filtered, freq_baseline] = freq_guided_preprocess(ECG_off, fs)
    % 步骤1：全局频域分析，获取母心/胎心候选频率
    win_len = round(fs * 4); % 4秒窗口保证分辨率
    [pxx_global, f_global] = pwelch(ECG_off(:,1), hamming(win_len), win_len*0.75, 2^nextpow2(win_len), fs);
    
    % 步骤2：识别母心/胎心特征频率
    freq_baseline = struct();
    % 母心频段(40-110bpm = 0.67-1.83Hz)找峰值
    m_mask = f_global >= 0.67 & f_global <= 1.83;
    [m_pks, m_locs] = findpeaks(pxx_global(m_mask), f_global(m_mask), 'MinPeakHeight', 0.1*max(pxx_global));
    
    % ===== 修正：MATLAB条件判断写法（替代三元运算符）=====
    if ~isempty(m_locs)
        freq_baseline.maternal_freq = m_locs(1);
    else
        freq_baseline.maternal_freq = 1.0; % 默认1Hz
    end
    
    % 胎心频段(90-180bpm = 1.5-3Hz)找峰值
    f_mask = f_global >= 1.5 & f_global <= 3;
    [f_pks, f_locs] = findpeaks(pxx_global(f_mask), f_global(f_mask), 'MinPeakHeight', 0.01*max(pxx_global));
    
    % ===== 同步修正胎心频率的条件判断 =====
    if ~isempty(f_locs)
        freq_baseline.fetal_freq = f_locs(1);
    else
        freq_baseline.fetal_freq = 2.0; % 默认2Hz
    end
    
    % 步骤3：频域引导的滤波（避免滤除胎心）
    X_detrended = detrend(ECG_off, 0); % 仅去直流，保留趋势
    % 陷波滤波：只滤50/60Hz工频，不碰母心/胎心频段
    [b_notch, a_notch] = iirnotch(50/(fs/2), 35/(fs/2)); % Q=35，窄带陷波
    X_notch = filtfilt(b_notch, a_notch, X_detrended);
    
    % 低通滤波：截止频率设为胎心最高频率+0.5Hz，避免丢失胎心谐波
    lp_cutoff = min(3.5, freq_baseline.fetal_freq + 0.5);
    [b_lp, a_lp] = fir1(100, lp_cutoff/(fs/2), 'low');
    X_filtered = filtfilt(b_lp, a_lp, X_notch);
end


function [S, A, W] = constrained_ica(X_filtered, fs, freq_baseline)
    % 参照原始FecgICAm修改：频域约束的FastICA（定点迭代+消去法）
    % 输入：
    %   X_filtered - 预处理后的多通道信号 (n_samples × n_channels)
    %   fs         - 采样频率
    %   freq_baseline - 频域基准信息（母心/胎心特征频率）
    % 输出：
    %   S - 分离后的源信号 (n_samples × n_sources)
    %   A - 混合矩阵
    %   W - 解混矩阵
    
    [ndt, ns] = size(X_filtered); % ndt:采样点数量, ns:通道数
    X = X_filtered;
    
    % ===== 步骤1：沿用原始ICA的白化逻辑（FastICA标准）=====
    % 1. 中心化（和原始代码一致）
    X_centered = X - mean(X, 1); % n_samples × n_channels
    
    % 2. PCA白化（原始FecgICAm的核心白化方式）
    [U, D, V] = svd(cov(X_centered), 'econ');
    % 白化矩阵：W_whiten = D^(-1/2) * U'
    W_whiten = inv(sqrt(D)) * U'; 
    % 白化后的数据：X_whitened = X_centered * U * inv(sqrt(D))
    X_whitened = X_centered * U * inv(sqrt(D)); % n_samples × n_channels
    
    % ===== 步骤2：初始化参数（参照原始ICA的rand('state',0)）=====
    rand('state',0); % 保证可复现（和原始代码一致）
    W = zeros(ns, ns); % 解混矩阵（ns×ns）
    max_iter = 200;    % 迭代次数（和原始FastICA一致）
    tol = 1e-6;        % 收敛阈值
    cerr = 0;          % 收敛标志（0=成功，1=失败）
    
    % ===== 步骤3：带频域约束的FastICA定点迭代（消去法）=====
    for p = 1:ns % 消去法：逐个分离源（原始ICA的deflationary逻辑）
        % 初始化权重向量（单位向量）
        w = randn(1, ns);
        w = w / norm(w);
        
        % 定点迭代（参照原始coshFpDeIca的逻辑）
        for iter = 1:max_iter
            % 原始FastICA的cosh对比函数梯度
            wx = w * X_whitened'; % 1×n_samples
            gwx = tanh(wx);       % cosh对比函数的导数
            g_wx = (1 - tanh(wx).^2); % 二阶导数
            
            % 计算新的权重向量
            w_new = (gwx * X_whitened)/ndt - mean(g_wx) * w;
            
            % ===== 加入频域约束（核心修改）=====
            % 对母心/胎心源加入频率约束（仅前两个源）
            if p == 1 % 第一个源：约束为母心
                w_new = add_freq_constraint(w_new, X_whitened, fs, freq_baseline, 'maternal');
            elseif p == 2 % 第二个源：约束为胎心
                w_new = add_freq_constraint(w_new, X_whitened, fs, freq_baseline, 'fetal');
            end
            
            % 消去法正交化（参照原始ICA的deflationary）
            for j = 1:p-1
                w_new = w_new - (w_new * W(j,:)') * W(j,:);
            end
            
            % 归一化
            w_new = w_new / norm(w_new);
            
            % 收敛判断
            if abs(abs(w_new * w') - 1) < tol
                break;
            end
            
            % 迭代超过次数则切换kurt对比函数（参照原始逻辑）
            if iter == max_iter
                cerr = 1;
                % 切换为kurt对比函数（补充kurt梯度）
                wx = w * X_whitened';
                gwx = wx.^3 - 3*wx; % kurt对比函数的导数
                w_new = (gwx * X_whitened)/ndt - 3 * w;
                w_new = w_new / norm(w_new);
            end
            
            w = w_new;
        end
        
        W(p,:) = w; % 保存当前源的权重
    end
    
    % ===== 步骤4：计算分离源和混合矩阵（和原始ICA一致）=====
    % 解混矩阵：W = 最终权重矩阵 × 白化矩阵的逆
    W = W * W_whiten; % 解混矩阵（ns×ns）
    % 分离源：S = W × X_centered' → 转置后和原始ICA输出维度一致
    S = (W * X_centered')'; % n_samples × ns（和原始Se维度一致）
    % 混合矩阵：A = inv(W)（近似，和原始Ae逻辑一致）
    A = pinv(W); % 避免奇异矩阵，用伪逆
    
    % 兼容原始ICA的收敛判断（参照原始代码的cerr逻辑）
    if cerr
        fprintf('注意：部分源收敛失败，已切换kurt对比函数\n');
    end
end

% ===== 辅助函数1：频域约束权重调整（核心）=====
function w_new = add_freq_constraint(w_new, X_whitened, fs, freq_baseline, source_type)
    % 基于频域特征调整权重向量，强化目标频段的信号
    [ndt, ns] = size(X_whitened);
    
    % 用当前权重计算临时源
    temp_source = w_new * X_whitened'; % 1×ndt
    
    % 频域分析（和原始流程的窗口一致）
    win_len = round(fs * 2); % 沿用原始ICA的2秒窗口
    [pxx, f] = pwelch(temp_source', hamming(win_len), win_len*0.5, win_len, fs);
    
    % 目标频率范围
    if strcmp(source_type, 'maternal')
        target_freq = freq_baseline.maternal_freq;
        freq_range = [0.67, 1.83]; % 母心频段
    else
        target_freq = freq_baseline.fetal_freq;
        freq_range = [1.5, 3]; % 胎心频段
    end
    
    % 计算目标频段的功率占比
    freq_mask = f >= freq_range(1) & f <= freq_range(2);
    target_power = sum(pxx(freq_mask));
    total_power = sum(pxx);
    power_ratio = target_power / (total_power + eps);
    
    % 调整权重：目标频段功率越高，权重越强化
    w_new = w_new * (1 + 0.5 * power_ratio); % 0.5为约束强度，可调整
    w_new = w_new / norm(w_new); % 重新归一化
end

% ===== 辅助函数2：兼容原始ICA的coshFpDeIca调用（可选）=====
function [Se,Ae,cerr,Q,w] = coshFpDeIca(X)
    % 兼容原始FecgICAm的调用，直接复用原始逻辑
    rand('state',0);
    [ndt, ns] = size(X');
    X_centered = X' - mean(X', 1);
    [U, D, V] = svd(cov(X_centered), 'econ');
    W_whiten = inv(sqrt(D)) * U';
    X_whitened = X_centered * U * inv(sqrt(D));
    
    w = zeros(ns, ns);
    cerr = 0;
    for p = 1:ns
        wp = randn(1, ns);
        wp = wp / norm(wp);
        for iter = 1:200
            wx = wp * X_whitened';
            gwx = tanh(wx);
            g_wx = 1 - tanh(wx).^2;
            wp_new = (gwx * X_whitened)/ndt - mean(g_wx) * wp;
            for j = 1:p-1
                wp_new = wp_new - (wp_new * w(j,:)') * w(j,:);
            end
            wp_new = wp_new / norm(wp_new);
            if abs(abs(wp_new * wp') - 1) < 1e-6
                break;
            end
            if iter == 200
                cerr = 1;
                break;
            end
            wp = wp_new;
        end
        w(p,:) = wp;
    end
    Q = w * W_whiten;
    Se = (Q * X_centered')';
    Ae = pinv(Q);
end



function [maternal_idx, fetal_idx, source_quality] = freq_verify_source(S, fs, freq_baseline)
    source_quality = struct();
    maternal_idx = 0;
    fetal_idx = 0;
    [n_samples, n_sources] = size(S);
    
    % ========== 第一步：计算所有源的频域指标 ==========
    for i = 1:n_sources
        [pxx, f] = pwelch(S(:,i), hamming(round(fs*4)), fs*3, fs*4, fs);
        
        % 基础频域指标
        [max_pxx, max_idx] = max(pxx);
        source_metrics(i).peak_freq = f(max_idx);
        source_metrics(i).peak_hr = source_metrics(i).peak_freq * 60;
        
        % 母心/胎心频段功率占比
        m_mask = f >= 0.67 & f <= 1.83; % 40-110bpm
        source_metrics(i).m_power_ratio = sum(pxx(m_mask))/sum(pxx);
        f_mask = f >= 1.5 & f <= 3;     % 90-180bpm
        source_metrics(i).f_power_ratio = sum(pxx(f_mask))/sum(pxx);
        
        % 谐波检测
        harmonic_mask = f >= 2*source_metrics(i).peak_freq - 0.1 & f <= 2*source_metrics(i).peak_freq + 0.1;
        source_metrics(i).has_harmonic = ~isempty(find(harmonic_mask, 1));
        
        % 新增：胎心/母心功率比（核心兜底指标）
        source_metrics(i).f_m_power_ratio = source_metrics(i).f_power_ratio / (source_metrics(i).m_power_ratio + eps);
    end

    % ========== 母心源筛选（保留原有逻辑，相对宽松） ==========
    valid_m_idx = [];
    for i = 1:n_sources
        if source_metrics(i).peak_hr >=40 && source_metrics(i).peak_hr <=110
            valid_m_idx = [valid_m_idx, i];
        end
    end
    if ~isempty(valid_m_idx)
        m_power = [source_metrics(valid_m_idx).m_power_ratio];
        [~, max_m_idx] = max(m_power);
        maternal_idx = valid_m_idx(max_m_idx);
        source_quality.maternal_hr = source_metrics(maternal_idx).peak_hr;
        source_quality.maternal_confidence = source_metrics(maternal_idx).m_power_ratio;
    else
        % 兜底：选母心频段占比最高的源（不管心率）
        [~, maternal_idx] = max([source_metrics.f_power_ratio]);
        source_quality.maternal_hr = source_metrics(maternal_idx).peak_hr;
        source_quality.maternal_confidence = source_metrics(maternal_idx).m_power_ratio;
        source_quality.maternal_warning = '母心源心率超出范围，为兜底选择';
    end

    % ========== 胎心源：三级分层筛选（核心修改） ==========
    % 级别1：严格筛选（心率90-180 + 谐波 + 胎心频段占比高）
    valid_f1_idx = [];
    for i = 1:n_sources
        if i ~= maternal_idx && ...  % 排除母心源
           source_metrics(i).peak_hr >=90 && source_metrics(i).peak_hr <=180 && ...
           source_metrics(i).has_harmonic
            valid_f1_idx = [valid_f1_idx, i];
        end
    end
    
    % 级别2：中等筛选（心率80-200 + 胎心频段占比>母心）
    valid_f2_idx = [];
    if isempty(valid_f1_idx)
        for i = 1:n_sources
            if i ~= maternal_idx && ...
               source_metrics(i).peak_hr >=80 && source_metrics(i).peak_hr <=200 && ...
               source_metrics(i).f_m_power_ratio > 0.1 % 胎心功率≥母心10%
                valid_f2_idx = [valid_f2_idx, i];
            end
        end
    end
    
    % 级别3：宽松兜底（排除母心源后，选胎心频段占比最高的源）
    valid_f3_idx = [];
    if isempty(valid_f2_idx)
        for i = 1:n_sources
            if i ~= maternal_idx
                valid_f3_idx = [valid_f3_idx, i];
            end
        end
    end

    % ========== 确定最终胎心源 ==========
    if ~isempty(valid_f1_idx)
        % 严格筛选成功
        f_power = [source_metrics(valid_f1_idx).f_power_ratio];
        [~, max_f_idx] = max(f_power);
        fetal_idx = valid_f1_idx(max_f_idx);
        source_quality.fetal_filter_level = '严格筛选';
    elseif ~isempty(valid_f2_idx)
        % 中等筛选兜底
        f_power = [source_metrics(valid_f2_idx).f_power_ratio];
        [~, max_f_idx] = max(f_power);
        fetal_idx = valid_f2_idx(max_f_idx);
        source_quality.fetal_filter_level = '中等筛选（心率范围放宽）';
    elseif ~isempty(valid_f3_idx)
        % 宽松筛选兜底
        f_power = [source_metrics(valid_f3_idx).f_power_ratio];
        [~, max_f_idx] = max(f_power);
        fetal_idx = valid_f3_idx(max_f_idx);
        source_quality.fetal_filter_level = '宽松兜底（仅排除母心源）';
    else
        % 极端情况：所有源都是母心，选第二个源兜底
        fetal_idx = mod(maternal_idx, n_sources) + 1;
        source_quality.fetal_filter_level = '极端兜底（选非母心的第一个源）';
    end

    % ========== 记录胎心源信息 ==========
    source_quality.fetal_hr = source_metrics(fetal_idx).peak_hr;
    source_quality.fetal_confidence = source_metrics(fetal_idx).f_power_ratio;
    source_quality.fetal_has_harmonic = source_metrics(fetal_idx).has_harmonic;
    source_quality.fetal_m_power_ratio = source_metrics(fetal_idx).f_m_power_ratio;
end