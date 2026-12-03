function run = wdr_dpcp_run_method(signal,cfg,method)
% 独立计时完整管线：WD、取峰、抽样、全部J、以及该方法的局部优化。
% 信号生成、真值误差统计、随机状态恢复、保存与绘图不在计时内。
totalTimer = tic;
timer = tic;
[wd,omega,tWd] = wdr_distribution(signal.x,cfg);
stage.wdSeconds = toc(timer);
timer = tic;
[ridge,amplitude,index] = wdr_ridge(wd,omega);
stage.ridgeSeconds = toc(timer);
timer = tic;
switch method
    case 1
        estimate = wdr_estimate(signal.x,cfg.t,tWd,ridge,cfg.mList,cfg);
    case 2
        estimate = wdr_dpcp_estimate(signal.x,cfg.t,tWd,ridge,cfg.mList,cfg);
    otherwise
        error('wdr:dpcp:UnknownMethod','未知对比方法编号。');
end
stage.estimatorSeconds = toc(timer);
run.totalSeconds = toc(totalTimer);
run.estimate = estimate; run.stage = stage;
run.ridge = ridge; run.ridgeAmplitude = amplitude; run.ridgeIndex = index;
end
