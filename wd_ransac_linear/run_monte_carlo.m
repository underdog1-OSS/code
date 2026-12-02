%% WD-RANSAC蒙特卡洛实验：打开本脚本，点击运行。
% 参数集中在modules/wdr_config.m中。
% 只生成一个大图：左侧最终MSE，右侧平均单次总运行时间。
% 数值保存在工作区result，图片由你手动保存，不自动写入文件。
scriptDir = fileparts(mfilename('fullpath'));
moduleDir = fullfile(fileparts(scriptDir),'modules');
addpath(moduleDir); addpath(scriptDir);
if exist('awgn','file')==0
    error('awgn函数需要安装并授权Communications Toolbox。');
end
cfg = wdr_config;

%% 1. 先与原程序函数作小规模逐项核对；检查恢复随机状态，不改变正式实验。
verification = verify_wdr(cfg);
assert(isscalar(cfg.mList),'当前绘图入口仅显示一个M预算。');
fprintf('WD-RANSAC：M=%d，每个SNR %d次，共%d个SNR。\n', ...
    cfg.mList,cfg.trials,numel(cfg.snrDb));

%% 2. 正式统计；和原程序一样，仅在整个实验开头设置一次随机种子。
result = wdr_monte_carlo(cfg);
result.verification = verification;

%% 3. 最终IF MSE和平均单次总运行时间，合并到一个figure。
% 建议文件名：WD_RANSAC_M3000_MSE_Runtime_1000trials.svg。
fig = figure('Name','WD-RANSAC：MSE与运行时间','Color','w', ...
    'Position',[100 100 1250 480]);
layout = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
ax = nexttile(layout);
plot(ax,result.snrDb,result.ransacMseDb(:,1),'b-o','LineWidth',1.5);
grid(ax,'on'); xlabel(ax,'SNR / dB（复噪声总功率）');
ylabel(ax,'最终 IF MSE / dB [(rad/s)^2]');
title(ax,'最终瞬时频率估计误差');
legend(ax,'WD-RANSAC','Location','best');
xlim(ax,[min(cfg.snrDb) max(cfg.snrDb)]);
ax = nexttile(layout);
plot(ax,result.snrDb,result.meanTotalSeconds,'b-s','LineWidth',1.5);
grid(ax,'on'); xlabel(ax,'SNR / dB（复噪声总功率）');
ylabel(ax,'平均单次总运行时间 / 秒');
title(ax,'完整估计耗时：WD、取峰、抽样和评分');
legend(ax,'WD-RANSAC','Location','best');
xlim(ax,[min(cfg.snrDb) max(cfg.snrDb)]);
title(layout,sprintf('WD-RANSAC；M=%d；每个SNR %d次',cfg.mList,cfg.trials));
fprintf('结果保存在工作区result；图像和数值不会自动保存。\n');
