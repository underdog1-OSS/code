%% 读取已有五方法MAT，补算成功指标并重绘2x2；不重新运行估计实验。
% 默认读取MAT目录里最新一份M=3000的O'Shea五方法原始结果。
% 如需指定旧文件，将下行inputMat改为绝对路径；原MAT不覆盖，统计另存一份。
inputMat = '';
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir),'modules'));
cfg = wdr_bound_config;
matDir = fullfile(cfg.outputDir,'MAT');
assert(isfolder(matDir),'MAT目录不存在：%s',matDir);
if isempty(inputMat)
    files = dir(fullfile(matDir,'WD_RANSAC_vs_PeakBound_OShea_M3000_*.mat'));
    assert(~isempty(files),'未找到已有的M=3000 O''Shea五方法MAT，请设置inputMat。');
    [~,latest] = max([files.datenum]);
    inputMat = fullfile(files(latest).folder,files(latest).name);
end
loaded = load(inputMat,'result');
assert(isfield(loaded,'result') && strcmp(loaded.result.status,'complete'), ...
    '所选MAT中必须包含已完成的result。');
result = wdr_bound_metrics(loaded.result,cfg.success.thresholdBins);
stamp = char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
result.postprocessing.sourceMatFile = inputMat;
result.postprocessing.processedAt = stamp;
result.postprocessing.description = ...
    '仅由已有逐次误差补算成功概率和成功条件MSE；保留原实验全部参数、估计与耗时。';
names = {'wdr_bound_metrics','wdr_bound_plot'};
result.postprocessing.sourceFiles = repmat(struct('name','','text',''),1,numel(names));
for k = 1:numel(names)
    result.postprocessing.sourceFiles(k).name = [names{k} '.m'];
    result.postprocessing.sourceFiles(k).text = fileread(which(names{k}));
end
result.cfg.outputDir = cfg.outputDir;
result.cfg.saveResults = true; result.cfg.saveFigure = false;
result.cfg.resultFile = fullfile(matDir,sprintf( ...
    'WD_RANSAC_PeakBound_Metrics2x2_M%d_%dtrials_%s.mat', ...
    result.cfg.mList,result.cfg.trials,stamp));
result.cfg.figureFile = '';
figureStem = 'WD_RANSAC_vs_PeakBound';
if result.cfg.bound.skipImpossibleComparisons, figureStem = [figureStem '_SkipInvalid']; end
figureStem = [figureStem '_OShea'];
result.cfg.suggestedFigureName = sprintf('%s_M%d_2x2_%dtrials.svg', ...
    figureStem,result.cfg.mList,result.cfg.trials);
result.cfg.notes{end+1,1} = ...
    '本次后处理将图更新为2x2；成功指标与门限见result.success，原始实验来源见postprocessing。';
assert(~isfile(result.cfg.resultFile),'输出MAT已存在：%s',result.cfg.resultFile);
save(result.cfg.resultFile,'result','-v7.3');
fig = wdr_bound_plot(result);
fprintf('读取已有MAT：%s\n',inputMat);
fprintf('新增指标MAT已自动保存：%s\n',result.cfg.resultFile);
fprintf('成功门限：IF RMSE <= %.3g个WD格（%.6g rad/s，%.6g Hz）。\n', ...
    result.success.thresholdBins,result.success.thresholdRadPerSecond,result.success.thresholdHz);
fprintf('工作区保留result和fig；图片请手动保存到：%s\n',result.cfg.outputDir);
fprintf('建议手动保存图片名：%s\n',result.cfg.suggestedFigureName);
