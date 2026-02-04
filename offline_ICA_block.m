
function [Qm, wm, Qf, wf] = offline_ICA_block(ECG, fs)
% -------------------------------------------------------
% 离线阶段：完整 ICA 计算
% 输入：ECG（Toff × C）
% 输出：Qm, wm, Qf, wf
% -------------------------------------------------------

cName = 0; graph = 0; dbFlag = 0; saveFig = 0;
qrsAf = [];

% ---- 预处理 ----
X  = FecgImpArtCanc(ECG, fs, cName, 0, saveFig);
Xd = FecgDetrFilt(X, fs, cName, graph, dbFlag);
Xf = FecgNotchFilt(Xd, fs, cName, graph, dbFlag);

% ---- 母体 ICA ----
[Se, Qm, wm] = FecgICAm(Xf, fs, cName, 0, dbFlag, saveFig);

% ---- 母体 QRS & 抵消 ----
qrsM = FecgQRSmDet(Se, fs, cName, 0, dbFlag, saveFig, qrsAf);
[Xr1, ~] = FecgQRSmCanc(Se, qrsM, fs, 0, 1, 1, 0, qrsAf);

% ---- 胎儿 ICA ----
[z, Qf, ~] = yanchibaihua3(Xr1', 1, 0);
[~, ~, wf] = FecgICAf(z', fs, cName, graph, dbFlag, saveFig);




end
