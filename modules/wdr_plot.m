function fig = wdr_plot(result)
% 在main历史V2的MSE与运行时间图后增加高评分候选统计。
% 只绘制WD-RANSAC，误差、计时和SNR口径沿用V2。
assert(isscalar(result.cfg.mList),'最终绘图入口只接受单个M预算。');
assert(isfield(result,'candidateStats'), ...
    '旧result没有候选统计，请重新运行run_monte_carlo生成诊断数据。');
tag = 'wdr_baseline_final_mse_runtime';
existing = findall(groot,'Type','figure','Tag',tag);
if isempty(existing)
    fig = figure('Name','WD-RANSAC：MSE、运行时间与候选统计','Color','w', ...
        'Tag',tag,'Position',[100 100 1750 500]);
else
    fig = existing(1);
    clf(fig);
    set(fig,'Name','WD-RANSAC：MSE、运行时间与候选统计', ...
        'Position',[100 100 1750 500]);
end
layout = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
ax = nexttile(layout);
plot(ax,result.snrDb,result.ransacMseDb(:,1),'b-o','LineWidth',1.5);
grid(ax,'on'); xlabel(ax,'SNR / dB（复噪声总功率）');
ylabel(ax,'最终 IF MSE / dB [(rad/s)^2]');
title(ax,'最终瞬时频率估计误差');
legend(ax,'WD-RANSAC','Location','best');
if numel(result.snrDb)>1, xlim(ax,[min(result.snrDb) max(result.snrDb)]); end

ax = nexttile(layout);
plot(ax,result.snrDb,result.meanTotalSeconds,'b-s','LineWidth',1.5);
grid(ax,'on'); xlabel(ax,'SNR / dB（复噪声总功率）');
ylabel(ax,'平均单次总运行时间 / 秒');
title(ax,'完整估计耗时：WD、取峰、抽样和评分');
legend(ax,'WD-RANSAC','Location','best');
if numel(result.snrDb)>1, xlim(ax,[min(result.snrDb) max(result.snrDb)]); end

ax = nexttile(layout);
counts = result.candidateStats.meanHighScoreCount(:,1);
plot(ax,result.snrDb,counts,'m-o','LineWidth',1.5);
grid(ax,'on'); xlabel(ax,'SNR / dB（复噪声总功率）');
ylabel(ax,sprintf('高评分候选平均数量 / 条（共%d条）',result.cfg.mList));
title(ax,{sprintf('距最佳相干功率不超过%g dB',result.candidateStats.gapDb), ...
    '高评分不等于接近真值'});
legend(ax,sprintf('J/Jmax >= %.3f',result.candidateStats.amplitudeRatio), ...
    'Location','best','Interpreter','none');
ylim(ax,[0 max(1,min(result.cfg.mList,1.1*max(counts)))]);
if numel(result.snrDb)>1, xlim(ax,[min(result.snrDb) max(result.snrDb)]); end
title(layout,sprintf('WD-RANSAC；M=%d；每个SNR %d次', ...
    result.cfg.mList,result.cfg.trials));
end
