function figures = wdr_sp_plot(result,visibility)
% 只创建/复用两张对比图，不导出图片，不创建其他诊断图。
if nargin<2, visibility = 'on'; end
figures = gobjects(1,2);
tags = {'wdr_sp_final_mse','wdr_sp_final_runtime'};
names = {'WD-RANSAC：最终MSE对比','WD-RANSAC：最终运行时间对比'};
for k = 1:2
    old = findall(groot,'Type','figure','Tag',tags{k});
    if isempty(old)
        figures(k) = figure('Name',names{k},'Tag',tags{k},'Color','w', ...
            'Visible',visibility,'Position',[100+60*k 100+60*k 850 520]);
    else
        figures(k) = old(1); clf(figures(k));
        set(figures(k),'Visible',visibility);
    end
    ax = axes(figures(k));
    if k==1, values = result.mseDb; else, values = result.meanTotalSeconds; end
    plot(ax,result.snrDb,values(:,1),'b-o','LineWidth',1.5); hold(ax,'on');
    plot(ax,result.snrDb,values(:,2),'r-s','LineWidth',1.5); grid(ax,'on');
    xlabel(ax,'SNR / dB（复噪声总功率）');
    if k==1
        ylabel(ax,'最终 IF MSE / dB [(rad/s)^2]');
        heading = '最终瞬时频率估计误差';
    else
        ylabel(ax,'平均单次完整估计耗时 / 秒');
        heading = '运行时间：包含WD、取峰、抽样、筛选和评分';
    end
    title(ax,{heading,sprintf('M=%d；目标L=%d（含边界同分）；阈值=%.1f格；每SNR %d次', ...
        result.cfg.mList,result.cfg.sp.keepCount,result.cfg.sp.epsilonBins,result.cfg.trials)});
    legend(ax,result.methodNames,'Location','best');
    if numel(result.snrDb)>1, xlim(ax,[min(result.snrDb) max(result.snrDb)]); end
end
end
