function run = wdr_bound_run_method(signal,cfg,method,validationStream)
% 三种方法分别重新执行完整估计；真值误差、存盘和核查不计时。
totalTimer = tic;
timer = tic;
[wd,omega,tWd] = wdr_distribution(signal.x,cfg);
stage.wdSeconds = toc(timer);
timer = tic;
ridge = wdr_ridge(wd,omega);
stage.ridgeSeconds = toc(timer);
timer = tic;
switch method
    case 1
        estimate = wdr_estimate(signal.x,cfg.t,tWd,ridge,cfg.mList,cfg);
    case 2
        estimate = wdr_bound_estimate(tWd,ridge,cfg,'full',validationStream);
    case 3
        estimate = wdr_bound_estimate(tWd,ridge,cfg,'bound',validationStream);
    otherwise
        error('wdr:bound:UnknownMethod','未知方法编号。');
end
stage.estimatorSeconds = toc(timer);
run.totalSeconds = toc(totalTimer);
run.estimate = estimate; run.stage = stage;
end
