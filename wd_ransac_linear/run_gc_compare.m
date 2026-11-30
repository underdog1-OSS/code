%% WD-RANSAC与单次图割重估：在MATLAB编辑器打开本文件并点击“运行”。
% 仅生成一个大图：左边最终IF MSE，右边平均单次总运行时间。
% 不自动保存图片、数据或日志；完整数值保留在工作区result。
% 3000轮原始抽样全部完成后，才对最终最好轨迹进行一次图割选点和WLS。
% 原始基线与改进方法共用signed WD峰点、信号和全部随机点对。
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir),'modules'));

%% 1. 实验配置；需要时只修改这里。
cfg = wdr_config('paper');
cfg.snrDb = -15:2:5;     % 按用户要求：-15,-13,...,3,5 dB。
cfg.trials = 1000;       % 每个SNR的Monte Carlo次数。
cfg.mList = 3000;        % 两方法共享的原始两点候选数量。
cfg.gcTauBins = 3;       % tau=3个实际频率格，本设置下为3*pi rad/s。
cfg.gcBeta = 0.25;       % 本简化能量的邻域权重，不是原文lambda。
cfg.showProgress = true;
% SNR保持原WD论文/旧run_monte_carlo口径：A^2/每个实噪声分量方差。
% 若换算成信号功率/复噪声总功率，数值需减去10*log10(2)=3.0103dB。
% 此入口不沿用师兄run_lo_compare里的abs(WD)或总复噪声SNR设置。

%% 2. 小规模预热，减小首次JIT开销对正式计时的影响；不生成图像。
warmCfg = cfg;
warmCfg.trials = 1;
warmCfg.snrDb = 0;
warmCfg.mList = min(32,cfg.mList);
warmCfg.showProgress = false;
warmCfg.seed = cfg.seed+10000000;
warmup = wdr_gc_compare(warmCfg);
clear warmup warmCfg;

%% 3. 正式对照；只有下面的正式试验进入result和最终两张子图。
fprintf('单次图割对照：M=%d，每个SNR %d次，SNR=-15:2:5 dB。\n', ...
    cfg.mList,cfg.trials);
fprintf('使用signed WD峰点、原WD论文SNR口径；总时间包含WD及全部估计处理。\n');
result = wdr_gc_compare(cfg);
disp(result.summary);

%% 4. 仅一个figure、两个子图；图片由你手动保存。
figure('Name','WD-RANSAC与单次图割重估对照','Color','w', ...
    'Position',[80 100 1250 470]);
layout = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

nexttile;
plot(result.snrDb,result.mseDb(:,1),'b-o','LineWidth',1.5); hold on;
plot(result.snrDb,result.mseDb(:,2),'r-s','LineWidth',1.5);
grid on;
xlabel('SNR / dB（原WD论文口径）');
ylabel('最终 IF MSE / dB [(rad/s)^2]');
title('最终瞬时频率估计误差');
legend(result.methodNames,'Location','best','Interpreter','none');
xticks(result.snrDb);
xlim([min(result.snrDb) max(result.snrDb)]);

nexttile;
plot(result.snrDb,1000*result.meanTotalSeconds(:,1),'b-o','LineWidth',1.5); hold on;
plot(result.snrDb,1000*result.meanTotalSeconds(:,2),'r-s','LineWidth',1.5);
grid on;
xlabel('SNR / dB（原WD论文口径）');
ylabel('平均单次总运行时间 / ms');
title('包含WD、取峰、抽样及完整估计');
legend(result.methodNames,'Location','best','Interpreter','none');
xticks(result.snrDb);
xlim([min(result.snrDb) max(result.snrDb)]);

title(layout,sprintf('M=%d；每个SNR %d次；tau=%g个频率格；beta=%g', ...
    cfg.mList,cfg.trials,cfg.gcTauBins,cfg.gcBeta),'Interpreter','none');
