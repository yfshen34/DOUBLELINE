function [qrsF_win_f, qrsF_win_cf, window_info] = online_test(ECG, fs, Qm, wm, Qf, wf, wt)
    % (前面代码保持不变) ...
    cName = 0; graph = 0; dbFlag = 0; qrsAf = []; saveFig = 0;
    
    X  = FecgImpArtCanc(ECG, fs, cName, 0, 0);
    Xd = FecgDetrFilt(X, fs, cName, graph, dbFlag);
    Xf = FecgNotchFilt(Xd, fs, cName, graph, dbFlag);
    Se_m = (wm * Qm * Xf')';
    [qrsM, ~] = FecgQRSmDet(Se_m, fs, cName, 0, dbFlag, 0, qrsAf);
    [Xr, ~] = FecgQRSmCanc(X, qrsM, fs, cName, 1, 1, saveFig, qrsAf);

    Xr = Xr.'; 
    [Nsignal, Nsample] = size(Xr);
    R = 1;
    xt = zeros((2*R+1)*Nsignal, Nsample);
    for k = 1:Nsignal
        xt((2*R+1)*(k-1)+1:(2*R+1)*k, :) = toeplitz([Xr(k, (R+1):-1:1), zeros(1, R)], [Xr(k, (R+1):end), zeros(1, R)]);
    end
    xt = xt - mean(xt, 2) * ones(1, Nsample);

    % --- 生成解混信号 ---
    Se_f  = (wf * Qf * xt)'; 
    Se_cf = (wt * Qf * xt)'; 

    % --- [核心修改] PSD 评分逻辑 ---
    num_f_chs = size(Se_f, 2);
    f_scores = zeros(1, num_f_chs);
    f_bpms   = zeros(1, num_f_chs);
    for ch = 1:num_f_chs
        % 调用下方的子函数
        [bpm, ~, ~, ~, ~, score] = run_smooth_core_v2(Se_f(:, ch), fs);
        f_scores(ch) = score;
        f_bpms(ch)   = bpm;
    end
    [max_s, best_idx] = max(f_scores);

    % --- 封装输出 ---
    window_info.Se_f_raw  = Se_f;
    window_info.Se_cf_raw = Se_cf;
    window_info.best_ch   = best_idx;
    window_info.max_score = max_s;
    window_info.est_bpm   = f_bpms(best_idx);

    % (后面 QRS 检测逻辑照旧) ...
    [qrsFcfica_f, ~] = FecgQRSfDet(Se_f, fs, cName, qrsM, graph, dbFlag, 0, 0, qrsAf);
    qrsF_win_f = qrsFcfica_f * fs;
    window_info.detected_qrs_f = length(qrsFcfica_f);

    [qrsFcfica_cf, ~] = FecgQRSfDet(Se_cf, fs, cName, qrsM, graph, dbFlag, 0, 0, qrsAf);
    qrsF_win_cf = qrsFcfica_cf * fs;
    window_info.detected_qrs_cf = length(qrsFcfica_cf);
end

% --- [修复] 修正后的子函数 (放在文件末尾) ---
function [bpm, pxx_dB, f_axis, matched_vals, matched_locs, final_score] = run_smooth_core_v2(x, fs)
    % 默认初始化，防止提前 return 导致未赋值
    bpm = NaN; 
    matched_vals = []; 
    matched_locs = []; 
    final_score = 0; % [重要] 必须初始化！
    pxx_dB = []; 
    f_axis = [];

    % 1. 光滑 Welch PSD
    seg_len = round(1.5 * fs); 
    if length(x) < seg_len, seg_len = length(x); end
    window = hamming(seg_len);
    noverlap = round(seg_len / 2);
    nfft = 65536; 
    
    [pxx, f] = pwelch(x, window, noverlap, nfft, fs);
    mask = f >= 0.8 & f <= 20.0; 
    f_axis = f(mask);
    pxx_roi = pxx(mask);
    pxx_dB = 10*log10(pxx_roi + eps); 
    
    global_max = max(pxx_dB);
    [all_pks_val, all_pks_loc] = findpeaks(pxx_dB, f_axis, ...
                                    'MinPeakHeight', global_max - 30, ... 
                                    'MinPeakProminence', 0.5, ...         
                                    'MinPeakDistance', 0.5);              
                                
    if length(all_pks_loc) < 2
        return; % 此时 final_score 已被初始化为 0，安全退出
    end
    
    % 3. 评分系统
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
            scores(i) = 0;
        else
            scores(i) = (hit_rate^2) * (match_count + energy_bonus); 
        end
    end
    
    [max_score, best_idx] = max(scores);
    final_score = max_score; % 更新最终分数
    
    if max_score >= 0.5 
        bpm = candidate_bpms(best_idx);
        % 反向标记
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
end