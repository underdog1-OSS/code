%% WD-RANSAC与DPCP局部优化：打开本脚本，点击运行。
% 参数：modules/wdr_dpcp_config.m；默认沿用M=3000、每SNR 1000次。
% 最终只有一张大图：左侧最终MSE，右侧平均完整运行时间。
% PNG保存在code/result；MAT检查点保存在code/result/WD_DPCP_RANSAC/MAT。
% 默认PNG：WD_RANSAC_vs_DPCP_LO_M3000_MSE_Runtime_1000trials.png。
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir),'modules')); addpath(scriptDir);
cfg = wdr_dpcp_config;

%% 1. 小规模数值检查；不产生可见图，不改变正式实验随机流。
verification = verify_wdr_dpcp(cfg);

%% 2. 正式配对对比；同信号、同点对，独立运行并计时完整管线。
fprintf('DPCP-LO对比：M=%d，每SNR %d次，最多%d次LO，每次最多%d轮。\n', ...
    cfg.mList,cfg.trials,cfg.dpcp.maxLocalAttempts,cfg.dpcp.maxIterations);
result = wdr_dpcp_compare(cfg);
result.verification = verification;

%% 3. 只显示一个figure中的两个最终对比子图。
fig = wdr_dpcp_plot(result);
if cfg.saveFigure
    figureFile = cfg.figureFile;
    if isempty(figureFile)
        figureFile = fullfile(cfg.outputDir,sprintf( ...
            'WD_RANSAC_vs_DPCP_LO_M%d_MSE_Runtime_%dtrials.png',cfg.mList,cfg.trials));
    end
    assert(isfolder(fileparts(figureFile)), ...
        '图片目录必须已经存在，请检查cfg.outputDir或cfg.figureFile。');
    exportgraphics(fig,figureFile,'Resolution',200);
    result.cfg.figureFile = figureFile;
    fprintf('最终单张对比图已保存：%s\n',figureFile);
end
wdr_dpcp_save(result);
if cfg.saveResults, fprintf('MAT数据已保存：%s\n',result.cfg.resultFile); end
fprintf('工作区保留result和fig；最终只有一张大图、两个子图。\n');
