function run = wdr_sp_run_method(signal,cfg,method)
% 分别计时完整管线；不共享已算出的WD/峰点，避免低估任一方法总耗时。
totalTimer = tic;
timer = tic;
[wd,omega,tWd] = wdr_distribution(signal.x,cfg);
stage.wdSeconds = toc(timer);
timer = tic;
[ridge,amplitude,ridgeIndex] = wdr_ridge(wd,omega);
stage.ridgeSeconds = toc(timer);
timer = tic;
switch method
    case 1
        estimate = wdr_estimate(signal.x,cfg.t,tWd,ridge,cfg.mList,cfg);
    case 2
        estimate = wdr_sp_estimate(signal.x,cfg.t,tWd,ridge,cfg);
    otherwise
        error('未知对比方法编号。');
end
stage.estimatorSeconds = toc(timer);
totalSeconds = toc(totalTimer);
run.estimate = estimate; run.totalSeconds = totalSeconds; run.stage = stage;
run.ridge = ridge; run.ridgeIndex = ridgeIndex; run.ridgeAmplitude = amplitude;
end
