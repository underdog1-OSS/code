%% WD-RANSAC与空间预筛版本对比：打开本脚本，点击运行。
% 配置：modules/wdr_sp_config.m；默认M=3000、阈值2格、目标L=1500。
% 保留第L名处全部同分模型；实际保留数量可能大于L。
% 仅显示两张图：最终MSE对比、最终完整运行时间对比。不会自动导出图片。
% MAT数据保存到code/result/WD_SP_RANSAC/MAT，每个SNR完成后更新。
% 外层code/result/WD_SP_RANSAC留给你保存结果图。
% 保存逐次随机状态、误差/耗时、筛选诊断、代表及最差案例、实际代码快照。
scriptDir = fileparts(mfilename('fullpath'));
moduleDir = fullfile(fileparts(scriptDir),'modules');
addpath(moduleDir); addpath(scriptDir);
cfg = wdr_sp_config;

%% 1. 小规模数值检查；不创建图片，不改变正式实验的随机流。
verification = verify_wdr_sp(cfg);

%% 2. 正式配对实验；两种方法使用相同信号与相同候选点对。
fprintf('对比实验：M=%d，目标L=%d，阈值%.6f rad/s，每SNR %d次。\n', ...
    cfg.mList,cfg.sp.keepCount,cfg.sp.epsilon,cfg.trials);
result = wdr_sp_compare(cfg);
result.verification = verification;
wdr_sp_save(result);

%% 3. 仅绘制两张最终对比图；数值及诊断已保存到MAT。
figures = wdr_sp_plot(result);
fprintf('诊断数据已保存：%s\n',result.cfg.resultFile);
fprintf('重放示例：replay = wdr_sp_replay(result, 1, 1);\n');
