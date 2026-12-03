function cfg = wdr_sp_config
% 空间预筛对比配置；沿用原基线的信号、网格、抽样、SNR和试验次数。
cfg = wdr_config;
cfg.version = 'WD-RANSAC与空间预筛WD-RANSAC对比';
cfg.sp.epsilonBins = 2;                  % 直线上下各2个WD频率间隔。
cfg.sp.epsilon = cfg.sp.epsilonBins*diff(cfg.omegaGrid(1:2));
cfg.sp.keepCount = 1500;                 % 目标L；边界同分全部保留，实际数量可能更大。
cfg.sp.timeCells = 16;                   % 将256个峰点时刻分成16组。
cfg.sp.frequencyGroupSize = 4;           % 每4个原WD频率采样位置合成一个查询格。
cfg.sp.modelBlockSize = 500;             % 一致点统计的模型分批大小。
cfg.sp.detailTrialsPerSnr = 2;            % 每个SNR前2次及最差案例保留完整候选数据。
cfg.saveResults = true;
cfg.warmup = true;
% 数值及诊断数据放在用户指定的MAT子目录；外层WD_SP_RANSAC留作结果图目录。
cfg.outputDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
    'result','WD_SP_RANSAC','MAT');
cfg.resultFile = '';                    % 留空则自动创建带时间戳的MAT文件。
cfg.notes = [cfg.notes; { ...
    '空间预筛先计算精确频率残差一致点数C，再选前L名及截止处所有同分模型。'; ...
    '原基线和改进版逐次使用相同信号、相同候选点对，均以全部原始样本计算J。'; ...
    '总计时分别包含WD、取峰、抽样、拟合和评分；改进版另计建格、统计和选择开销。'; ...
    '按试验交替两种方法的执行先后；保存计时分解、赢家保留情况和逐次随机状态。'; ...
    '频率残差直接相减，不作周期折回；不改变原WD双端点频率网格。'; ...
    '只绘制最终MSE和完整运行时间两张图；不自动导出任何图片。'}];
end
