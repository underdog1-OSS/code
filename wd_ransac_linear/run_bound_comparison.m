%% 原J、峰点评分、上界拒绝及最终一次O'Shea精化：打开本脚本，点击运行。
% 参数：modules/wdr_bound_config.m；仅M=3000，每SNR 1000次。
% 最终一张2x2大图：左上全样本MSE、右上成功概率、左下成功条件MSE、右下完整耗时。
% 每个子图五条曲线；成功门限为1个实际WD频率格，配置见cfg.success.thresholdBins。
% 实验结束自动保存完整result到result/WD_AccScore_RANSAC/MAT；用户预先创建目录。
% 图片由用户手动保存到WD_AccScore_RANSAC，不自动导出图片或保存检查点。
% 建议图片名由cfg.suggestedFigureName给出，并在运行结束时打印。
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir),'modules')); addpath(scriptDir);
cfg = wdr_bound_config;
verification = struct;
if cfg.runVerification
    verification.baseline = verify_wdr(cfg);
    verification.bound = verify_wdr_bound(cfg);
    verification.oshea = verify_wdr_oshea(cfg);
end
fprintf('峰点评分对比：M=%d，每SNR %d次，tau=%.1f格，每轮%d个峰点。\n', ...
    cfg.mList,cfg.trials,cfg.bound.thresholdBins,cfg.bound.observationBlockSize);
fprintf('评价成功门限：最终IF RMSE <= %.3g个WD格（%.6g rad/s，%.6g Hz）。\n', ...
    cfg.success.thresholdBins,cfg.success.thresholdBins*diff(cfg.omegaGrid(1:2)), ...
    cfg.success.thresholdBins*diff(cfg.omegaGrid(1:2))/(2*pi));
result = wdr_bound_compare(cfg);
result.verification = verification;
if result.cfg.saveResults
    save(result.cfg.resultFile,'result','-v7.3');
    fprintf('完整MAT数据已自动保存：%s\n',result.cfg.resultFile);
end
fig = wdr_bound_plot(result);
if result.cfg.saveFigure
    exportgraphics(fig,result.cfg.figureFile,'Resolution',200);
    fprintf('最终单张对比图已保存：%s\n',result.cfg.figureFile);
end
fprintf('工作区保留result和fig；最终仅一张大图、2x2四个子图。\n');
fprintf('图片请手动保存到：%s\n',result.cfg.outputDir);
fprintf('建议手动保存图片名：%s\n',result.cfg.suggestedFigureName);
