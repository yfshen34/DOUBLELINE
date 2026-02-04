
function qrs = detect_qrs_with_freq_validation(signal, fs, features)
    % 频域验证的QRS检测
    
    % 使用传统方法检测QRS
    qrs_candidate = FecgQRSmDet(signal, fs, 'validated', 0, 0, 0, []);
    
    % 频域验证：检查检测到的QRS是否符合心率
    if ~isempty(qrs_candidate) && length(qrs_candidate) > 2
        rr_intervals = diff(qrs_candidate) / fs;
        estimated_hr = 60 / mean(rr_intervals);
        
        % 从频域特征估计的心率
        freq_hr = features.harmonic_analysis.best_f0 * 60;
        
        % 如果两者差异太大，可能检测错误
        hr_diff = abs(estimated_hr - freq_hr) / freq_hr;
        
        if hr_diff > 0.3  % 30%差异
            fprintf('⚠ QRS检测与频域分析不一致: %.0f bpm vs %.0f bpm\n', ...
                estimated_hr, freq_hr);
            
            % 使用频域估计的心率重新检测
            expected_rr = 60 / freq_hr * fs;  % 采样点
            qrs = refine_qrs_by_frequency(signal, qrs_candidate, expected_rr, fs);
        else
            qrs = qrs_candidate;
            fprintf('✓ QRS检测与频域分析一致: %.0f bpm\n', estimated_hr);
        end
    else
        qrs = qrs_candidate;
    end
end