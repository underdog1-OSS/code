function fig = wdr_bound_plot(result,visibility,fig)
% 一个figure、2x2四子图、五条方法曲线；旧MAT可直接补算成功统计。
if nargin<2, visibility = 'on'; end
result = wdr_bound_metrics(result);
tag = 'wdr_bound_final_comparison';
if nargin<3 || isempty(fig)
    existing = findall(groot,'Type','figure','Tag',tag);
    if isempty(existing)
        fig = figure('Name','WD-RANSAC、峰点评分与O''Shea精化','Tag',tag, ...
            'Color','w','Visible',visibility,'Position',[100 60 1320 900]);
    else
        fig = existing(1);
    end
end
clf(fig); set(fig,'Visible',visibility,'Position',[100 60 1320 900]);
layout = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
styles = {'k-o','b--s','r-^','m-d','g-.v'};
panelValues = {result.mseDb,100*result.success.probability, ...
    result.success.conditionalMseDb,1e3*result.meanTotalSeconds};
for panel = 1:4
    ax = nexttile(layout); hold(ax,'on');
    values = panelValues{panel};
    for method = 1:numel(result.methodNames)
        plot(ax,result.snrDb,values(:,method),styles{method},'LineWidth',1.5);
    end
    grid(ax,'on'); xlabel(ax,'SNR / dB（复噪声总功率）');
    switch panel
        case 1
            ylabel(ax,'最终 IF MSE / dB [(rad/s)^2]');
            title(ax,{'全样本MSE对比','保留全部成功与失败试验'});
        case 2
            ylabel(ax,'估计成功概率 / %');
            title(ax,{'估计成功概率',sprintf('IF RMSE <= %.4g rad/s（%.4g Hz）', ...
                result.success.thresholdRadPerSecond,result.success.thresholdHz)});
            ylim(ax,[0 100]); yticks(ax,0:20:100);
        case 3
            ylabel(ax,'成功条件 IF MSE / dB [(rad/s)^2]');
            title(ax,{'成功条件下的MSE','各方法自身成功试验；无成功样本处留空'});
        case 4
            ylabel(ax,'平均单次完整估计耗时 / ms');
            title(ax,{'完整运行时间对比','包含各方法全部计算与最终精化验收'});
    end
    legend(ax,result.methodNames,'Location','best','Interpreter','none');
    if numel(result.snrDb)>1, xlim(ax,[min(result.snrDb) max(result.snrDb)]); end
end
heading = sprintf('M=%d；每SNR %d次；tau=%.1f格；每轮%d个峰点', ...
    result.cfg.mList,result.cfg.trials,result.cfg.bound.thresholdBins, ...
    result.cfg.bound.observationBlockSize);
if isfield(result.cfg,'oshea')
    title(layout,{heading,sprintf('O''Shea平均%d点；仅精化最终胜者；成功门限=%.3g个WD格（评价门限）', ...
        result.cfg.oshea.windowLength,result.success.thresholdBins)});
else
    title(layout,{heading,sprintf('成功门限=%.3g个实际WD频率格',result.success.thresholdBins)});
end
end
