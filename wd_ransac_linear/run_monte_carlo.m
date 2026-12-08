%% WD-RANSAC蒙特卡洛实验：打开本脚本，点击运行。
% 参数集中在modules/wdr_config.m中。
% 基线恢复自main历史V2；只加候选统计，最终一张大图包含三个子图。
% 左侧最终MSE，中间平均单次总运行时间，右侧高评分候选平均数量。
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
assert(isscalar(cfg.mList) && cfg.mList==3000,'当前正式实验固定M=3000。');
fprintf('WD-RANSAC：M=%d，每个SNR %d次，共%d个SNR。\n', ...
    cfg.mList,cfg.trials,numel(cfg.snrDb));

%% 2. 正式统计；和原程序一样，仅在整个实验开头设置一次随机种子。
result = wdr_monte_carlo(cfg);
result.verification = verification;

%% 3. 保留V2的MSE与总运行时间曲线，增加第三个候选统计子图。
% 建议文件名：WD_RANSAC_M3000_MSE_Runtime_Candidates_1000trials.svg。
% 逐次候选数量/比例/最高分/门限及汇总位于result.candidateStats。
fig = wdr_plot(result);
fprintf('结果保存在工作区result；图像和数值不会自动保存。\n');
