
function [Qm, wm, Qf, wf,wt,Ser,yt1] = offline_test(ECG, fs)
cName =0; saveFig =0; dbFlag=0;qrsAf=0;
saveFigRRf =0;
graph =0;
ann =0;

X=FecgImpArtCanc(ECG,fs,cName,0,saveFig);
Xd=FecgDetrFilt(X,fs,cName,0,saveFig);
Xf=FecgNotchFilt(Xd,fs,cName,0,saveFig);

[Se,Qm,wm]=FecgICAm(Xf,fs,cName,0,dbFlag,saveFig);
% [Se,fs]=FecgInterp(Se,fs,inter,cName,0);
qrsM=FecgQRSmDet(Se,fs,cName,0,dbFlag,saveFig,qrsAf);
Xr1=FecgQRSmCanc(Se,qrsM,fs,cName,1,1,saveFig,qrsAf);

% Xr = derivative(Xr1,fs);
[z,Qf,~]=yanchibaihua3(Xr1',1 ,0);
z1=z;

[Ser,~,wf]=FecgICAf(z',fs,cName,graph,dbFlag,saveFig);


peakinterval=0.3*fs;
debug=0;
ann1=ann/1000*fs;

yc=dis_spike(Ser',0.6);

F=[];
for i=1:size(yc,1)
    [F1,F2,yc(i,:),th]=getspike(yc(i,:),fs,peakinterval,debug,ann1);
    F=[F,F1];
end

% ----generate reference signal,20ms----
win=0.01*fs;
if ~isempty(F)
    refer=zeros(size(F,2),size(Ser,1));
    for i=1:size(F,2)
        if ~isempty(F{i})
            for j=1:size(F{i},2)
                refer(i,max(F{i}(j)-win,1):min(F{i}(j)+win,size(Ser,1)))=1;
            end
        end

    end
end

% ----constraint fastICA ----
i=1;
qrsFcfica=cell(1,size(refer,1));
wt=zeros(size(refer,1),size(z,1));
while i<=size(refer,1)

    [yt, wtt] = cfICA(z, refer(i,:),qrsM,qrsAf,fs);
    wt(i,:)=wtt;
    % qrsFcfica{i}= FecgQRSfDet(yt',fs,cName,qrsM,graph,dbFlag,0,saveFigRRf,qrsAf);

    i=i+1;

close all
end
yt1=wt*z;
 qrsf=FecgQRSfDet(yt1',fs,cName,qrsM,graph,dbFlag,0,saveFigRRf,qrsAf);
 qrsf=floor(qrsf*fs);
%  [Xr11,resi]=FecgQRSfCanc(Ser1,qrsf,fs,cName,1,1,saveFig,qrsAf);
end