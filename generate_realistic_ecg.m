function [ecg_sim, t] = generate_realistic_ecg(fs, duration, heart_rate)
    % 生成更真实的心电信号
    % fs: 采样率
    % duration: 持续时间（秒）
    % heart_rate: 心率（bpm）
    
    t = 0:1/fs:duration;
    N = length(t);
    
    % 基础频率 (Hz)
    f0 = heart_rate / 60;
    
    % 心电模型参数（基于McSharry模型简化）
    % 每个心拍包含：P波, QRS复合波, T波
    ecg_template = zeros(1, round(fs * 1.2/f0));  % 每个心拍的模板
    
    % 在模板中创建心拍特征
    t_beat = (0:length(ecg_template)-1)/fs;
    
    % QRS复合波（主要部分）
    qrs_width = 0.08;  % 80ms
    qrs_center = 0.2;  % 在模板中的位置
    qrs = exp(-((t_beat - qrs_center).^2)/(2*(qrs_width/2)^2));
    
    % P波（QRS前）
    p_width = 0.06;
    p_center = qrs_center - 0.12;
    p_wave = 0.3 * exp(-((t_beat - p_center).^2)/(2*(p_width/2)^2));
    
    % T波（QRS后）
    t_width = 0.12;
    t_center = qrs_center + 0.25;
    t_wave = 0.2 * exp(-((t_beat - t_center).^2)/(2*(t_width/2)^2));
    
    % 组合
    ecg_template = 1.0*qrs + p_wave + t_wave;
    
    % 周期性重复
    beat_interval = round(fs / f0);
    ecg_sim = zeros(1, N);
    
    for beat_start = 1:beat_interval:N
        beat_end = min(beat_start + length(ecg_template) - 1, N);
        template_length = beat_end - beat_start + 1;
        ecg_sim(beat_start:beat_end) = ecg_template(1:template_length);
    end
    
    % 添加基线漂移
    baseline = 0.1 * sin(2*pi*0.1*t);
    
    % 添加肌电噪声
    emg_noise = 0.05 * randn(size(t));
    
    % 组合
    ecg_sim = ecg_sim + baseline + emg_noise;
    
    % 归一化
    ecg_sim = ecg_sim / std(ecg_sim);
end