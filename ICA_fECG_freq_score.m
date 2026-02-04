function score = ICA_fECG_freq_score(s, fs, cfg)
% ---------------------------------------------------------
% ICA_fECG_freq_score
% 胎心 ICA 分量频域 + Hilbert 包络评分
%
% 输入：
%   s   : 1 × N ICA 分量（时域）
%   fs  : 采样率
%   cfg : 可选配置结构体
%
% 输出：
%   score.total   : 综合评分 [0,1]
%   score.f0      : 包络主频 (Hz)
%   score.hr_bpm  : 心率估计 (bpm)
%   score.debug   : 中间调试信息
% ---------------------------------------------------------

%% ========== 参数 ==========
if nargin < 3, cfg = struct(); end

cfg.f_hr_range   = getfield_def(cfg, 'f_hr_range', [2.0 3.5]); % 胎心Hz
cfg.bp_ecg       = getfield_def(cfg, 'bp_ecg', [8 40]);        % ECG 有效带
cfg.env_lp       = getfield_def(cfg, 'env_lp', 5);             % 包络低通
cfg.med_win_sec  = getfield_def(cfg, 'med_win_sec', 0.25);     % 中值窗
cfg.w_psd        = getfield_def(cfg, 'w_psd', 0.4);
cfg.w_acf        = getfield_def(cfg, 'w_acf', 0.4);
cfg.w_stab       = getfield_def(cfg, 'w_stab', 0.2);

s = s(:)' - mean(s);

%% ========== Step 1：ECG 频带约束 ==========
[b,a] = butter(3, cfg.bp_ecg/(fs/2), 'bandpass');
sf = filtfilt(b,a,s);

%% ========== Step 2：Hilbert 包络 ==========
env = abs(hilbert(sf));

med_win = max(3, round(cfg.med_win_sec * fs));
env = medfilt1(env, med_win);

[b2,a2] = butter(2, cfg.env_lp/(fs/2), 'low');
env = filtfilt(b2,a2,env);

env = env - mean(env);

%% ========== Step 3：包络 PSD ==========
nfft = max(1024, 2^nextpow2(length(env)));
[P,f] = pwelch(env, hamming(round(length(env)/4)), [], nfft, fs);

idx_hr = f >= cfg.f_hr_range(1) & f <= cfg.f_hr_range(2);
P_hr = P(idx_hr);
f_hr = f(idx_hr);

[~,i0] = max(P_hr);
f0 = f_hr(i0);
hr_bpm = 60 * f0;

psd_score = sum(P_hr) / sum(P);

%% ========== Step 4：自相关节律性 ==========
[acf,lags] = xcorr(env, 'coeff');
lags = lags / fs;

valid = lags > 0.2 & lags < 0.6; % 100–300 bpm
acf_valid = acf(valid);
acf_score = max(acf_valid);

%% ========== Step 5：节律稳定性 ==========
[pks,locs] = findpeaks(env, 'MinPeakDistance', round(0.25*fs));
if numel(locs) >= 3
    rr = diff(locs)/fs;
    stab_score = 1 - min(std(rr)/mean(rr), 1);
else
    stab_score = 0;
end

%% ========== 综合评分 ==========
total = ...
    cfg.w_psd  * psd_score + ...
    cfg.w_acf  * acf_score + ...
    cfg.w_stab * stab_score;

total = min(max(total,0),1);

%% ========== 输出 ==========
score.total  = total;
score.f0     = f0;
score.hr_bpm = hr_bpm;
score.debug.env        = env;
score.debug.f          = f;
score.debug.P          = P;
score.debug.psd_score  = psd_score;
score.debug.acf_score  = acf_score;
score.debug.stab_score = stab_score;
end

%% ========== 小工具 ==========
function v = getfield_def(s, f, d)
if isfield(s,f), v = s.(f); else, v = d; end
end
