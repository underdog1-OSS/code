function fig = wdr_bound_plot(result,visibility,fig)
% 一个figure、两个子图、三条方法曲线；不生成任何额外诊断图。
if nargin<2, visibility = 'on'; end
tag = 'wdr_bound_final_comparison';
if nargin<3 || isempty(fig)
    existing = findall(groot,'Type','figure','Tag',tag);
    if isempty(existing)
        fig = figure('Name','WD-RANSAC与峰点评分上界拒绝','Tag',tag, ...
            'Color','w','Visible',visibility,'Position',[100 100 1320 500]);
    else
        fig = existing(1);
    end
end
clf(fig); set(fig,'Visible',visibility);
layout = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
styles = {'k-o','b--s','r-^'};
for panel = 1:2
    ax = nexttile(layout); hold(ax,'on');
    if panel==1, values = result.mseDb; else, values = 1e3*result.meanTotalSeconds; end
    for method = 1:3
        plot(ax,result.snrDb,values(:,method),styles{method},'LineWidth',1.5);
    end
    grid(ax,'on'); xlabel(ax,'SNR / dB（复噪声总功率）');
    if panel==1
        ylabel(ax,'最终 IF MSE / dB [(rad/s)^2]');
        title(ax,{'最终MSE对比','全量与上界新评分的曲线应重合'});
    else
        ylabel(ax,'平均单次完整估计耗时 / ms');
        title(ax,{'最终运行时间对比','包含WD、取峰、抽样、评分与筛选'});
    end
    legend(ax,result.methodNames,'Location','best','Interpreter','none');
    if numel(result.snrDb)>1, xlim(ax,[min(result.snrDb) max(result.snrDb)]); end
end
title(layout,sprintf('M=%d；每SNR %d次；tau=%.1f格；每轮%d个峰点', ...
    result.cfg.mList,result.cfg.trials,result.cfg.bound.thresholdBins, ...
    result.cfg.bound.observationBlockSize));
end
