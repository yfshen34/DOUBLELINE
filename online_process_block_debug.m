
function [qrsF_win, window_info] = online_process_block_debug(ECG, fs, Qm, wm, Qf, wf,wt)

    cName = 0; graph = 0; dbFlag = 0;
    qrsAf = [];
    saveFig = 0;

X  = FecgImpArtCanc(ECG, fs, cName, 0, 0);
Xd = FecgDetrFilt(X, fs, cName, graph, dbFlag);
Xf = FecgNotchFilt(Xd, fs, cName, graph, dbFlag);
disp(['wm的维度：', num2str(size(wm))]); 
disp(['Qm的维度：', num2str(size(Qm))]); 
Se_m = (wm * Qm * Xf')';


[qrsM,~]=FecgQRSmDet(Se_m,fs,cName,0,dbFlag,0,qrsAf);


 [Xr,~]=FecgQRSmCanc(X,qrsM,fs,cName,1,1,saveFig,qrsAf);

Xr = Xr.';   % 强制：Xr = [Nsignal × Nsample]
[Nsignal, Nsample] = size(Xr);
    R=1;
    xt = zeros((2*R+1)*Nsignal,Nsample);
    for k= 1:Nsignal
        xt((2*R+1)*(k-1)+1:(2*R+1)*k,:)=toeplitz([Xr(k,(R+1):-1:1),zeros(1,R)],[Xr(k,(R+1):end),zeros(1,R)]);%xt为扩展矩阵
    end
    xt=xt-mean(xt,2)*ones(1,Nsample);
disp(['wf的维度：', num2str(size(wf))]); 
disp(['Qf的维度：', num2str(size(Qf))]); 
disp(['xt的维度：', num2str(size(xt))]); 
Se_f = (wf * Qf * xt)';
Se_cf = (wt * Qf *xt)';

[qrsFcfica_f,~]=FecgQRSfDet(Se_f,fs,cName,qrsM,graph,dbFlag,0,0,qrsAf);
qrsF_win_f=qrsFcfica_f*fs;
window_info.detected_qrs_f = length(qrsFcfica_f);

 [qrsFcfica_cf,~]=FecgQRSfDet(Se_cf,fs,cName,qrsM,graph,dbFlag,0,0,qrsAf);  
qrsF_win_cf=qrsFcfica_cf*fs;
window_info.detected_qrs_cf = length(qrsFcfica_cf);
    
end

