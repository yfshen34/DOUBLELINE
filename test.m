load('a05.mat');
txt_file_path = 'E:\set-a\set-a\a05.fqrs.txt';
qrsAf = load(txt_file_path); 
fs=1000;
ECG=data05;
saveFig = 0;

[qrsF, offline_info , online_info , total_info] = run_doubleline(ECG, fs);
% save('fetal_qrs_results.mat', 'qrsF', 'debug_info');


% offset=10000.0;
qrsAf=qrsAf(qrsAf >= 9950);
qrsF_all_global=qrsF;
fs=1000;

% 
% tolerance=0.05*fs;
% [Sen, PPV, F1, TP, FP, FN] = evaluate_qrs_performance(qrsAf, qrsF_all_global, fs);
% 
% % recall = calculateRecallRate(qrsAf, qrsF_all_global, tolerance);
% % precision = calculatePrecision(qrsAf, qrsF_all_global, tolerance);
% plotSignalComparisonSamples(qrsAf, qrsF, fs, PPV, Sen);
% 
% fprintf('=== 综合评估结果 ===\n');
% fprintf('敏感度(Sen):   %.1f%% (关注漏检)\n', Sen*100);
% fprintf('阳性预测值(PPV): %.1f%% (关注误报)\n', PPV*100);
% fprintf('F1分数:       %.3f (综合平衡指标)\n', F1);