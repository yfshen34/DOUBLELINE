% T = readmatrix('E:\SetA\a05.csv');
% ECG=T(:,2:5);
% txt_file_path = 'E:\SetA\a05.fqrs.txt';
% addpath 'E:\mat_c\mat_c_fecg'
% qrsAf = load(txt_file_path); 
% fs=1000;
% ECG=data05;



addpath 'E:\mat_c\mat_c_fecg'%调用mat_C
addpath 'E:\2025Data\12.27医院实采2例'%数据路径
load('u139601.mat');
ECG=emg_data';
ECG=ECG(40001:160000,:);
fs=200;


saveFig = 0;

[qrsF, offline_info , online_info , total_info] = run_doubleline(ECG, fs);
% save('fetal_qrs_results.mat', 'qrsF', 'debug_info');


