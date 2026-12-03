function fig = wdr_dpcp_plot(result,visibility,fig)
% 最终只用一个figure、两个子图；不创建诊断图，不自动导出图片。
if nargin<2, visibility = 'on'; end
tag = 'wdr_dpcp_final_comparison';
if nargin<3 || isempty(fig)
    existing = findall(groot,'Type','figure','Tag',tag);
    if isempty(existing)
        fig = figure('Name','WD-RANSAC与DPCP局部优化','Tag',tag, ...
            'Color','w','Visible',visibility,'Position',[100 100 1320 500]);
    else
        fig = existing(1);
    end
end
clf(fig); set(fig,'Visible',visibility);
layout = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for k = 1:2
    ax = nexttile(layout);
    if k==1, values = result.mseDb; else, values = 1e3*result.meanTotalSeconds; end
    plot(ax,result.snrDb,values(:,1),'b-o','LineWidth',1.5); hold(ax,'on');
    plot(ax,result.snrDb,values(:,2),'r-s','LineWidth',1.5);
    grid(ax,'on'); xlabel(ax,'SNR / dB（复噪声总功率）');
    if k==1
        ylabel(ax,'最终 IF MSE / dB [(rad/s)^2]');
        title(ax,'最终MSE对比');
    else
        ylabel(ax,'平均单次完整估计耗时 / ms');
        title(ax,{'最终运行时间对比','包含WD、取峰、抽样、评分及局部优化'});
    end
    legend(ax,result.methodNames,'Location','best','Interpreter','none');
    if numel(result.snrDb)>1, xlim(ax,[min(result.snrDb) max(result.snrDb)]); end
end
title(layout,sprintf('M=%d；每SNR %d次；LO门限%.1f格；最多%d次LO，每次最多%d轮', ...
    result.cfg.mList,result.cfg.trials,result.cfg.dpcp.inlierBins, ...
    result.cfg.dpcp.maxLocalAttempts,result.cfg.dpcp.maxIterations));
end
