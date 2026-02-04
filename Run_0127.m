% T = readmatrix('E:\SetA\a06.csv');
% ECG=T(:,2:5);
% txt_file_path = 'E:\SetA\a06.fqrs.txt';
% addpath 'E:\mat_c\mat_c_fecg'
% qrsAf = load(txt_file_path); 
% fs=1000;
addpath 'E:\0125_selectsource'
addpath 'C:\Users\yfshen\Downloads\mat_c代码\mat_c代码'
addpath 'C:\Users\yfshen\Downloads'
load('u139601.mat');
ECG=emg_data';
ECG=ECG(40001:52000,:);
fs=200;
qrsAf=0;

cName =0; saveFig =0; dbFlag=0;
saveFigRRf =0;
graph =0;
ann =0;

off_win = 10;      off_win = off_win * fs;
off_step = 20;     off_step = off_step * fs;
on_win  = 5;       on_win  = on_win  * fs;
on_step  = 0.5;    on_step  = on_step  * fs;

 [qrsF_f, qrsF_cf, offline_info, online_info, total_info] = doubleline_test(ECG, fs,off_win,off_step,on_win,on_step);