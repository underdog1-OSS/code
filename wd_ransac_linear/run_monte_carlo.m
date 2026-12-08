%% 固定M=3000：一张大图显示最终MSE、完整运行时间和高评分候选数量。
% 在编辑器中点击“运行”；第一次可把下面的 preset 改为 'quick'。
% 'paper'：每个 SNR 1000 次；'quick'：每个 SNR 50 次，用于检查流程。
% 左侧最终MSE，中间完整运行时间，右侧高评分候选的跨试验平均数量。
% 高分边界为距最佳相干功率不超过1dB，可在配置中修改；不使用真值判定。
% 当前不绘制其他M，也不包含Viterbi曲线。
% 原文没有交代的参数分布、高斯抽样参数等，已在 wdr_config.m 中注明。
% 运行中可在命令行窗口看到进度，无需在那里输入任何命令。
% 计算结果保留在工作区 result 变量中，不自动生成数据、图片或日志文件。
% Open and click Run. The full paper-sized experiment can take many minutes.
% To learn the code first, change preset to 'quick' (50 trials at each SNR).
% This implements WD maxima and WD-RANSAC with M=3000 only.
% The Viterbi comparison is not implemented: its transition model/penalties
% are not specified in this paper. Thus this is not every curve in Fig. 1.
% See wdr_config.m for the explicitly documented choices where the paper
% omits details. Do not interpret this as the author's original source code.
% No MAT, CSV, figure, log, or other output files are automatically written.
scriptDir = fileparts(mfilename('fullpath')); % 本文件所在的 wd_ransac_linear 文件夹
moduleDir = fullfile(fileparts(scriptDir), 'modules'); % 旁边的 modules 文件夹
addpath(moduleDir);
preset = 'paper';            % 'paper': 1000 trials/SNR; 'quick': 50 trials/SNR
cfg = wdr_config(preset);
assert(isscalar(cfg.mList) && cfg.mList==3000,'当前正式实验固定M=3000。');

%% 1. Monte Carlo 实验：每次重新生成参数、噪声和随机点对
result = wdr_monte_carlo(cfg);

%% 2. 只创建/复用一个figure中的三个子图；不自动导出图片。
% MSE先平均平方误差再转dB；计时不包含候选统计、真值误差统计与绘图。
% 逐次数量/比例/最高分/门限及汇总位于result.candidateStats。
% 建议保存名：WD_RANSAC_M3000_MSE_Runtime_Candidates_1000trials.svg。
fig = wdr_plot(result);
fprintf('\nDone. Per-trial errors and settings remain in workspace variable result.\n');
fprintf('M=3000 only. One figure: final MSE, complete runtime and high-score candidates.\n');

