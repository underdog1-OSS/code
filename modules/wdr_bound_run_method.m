function run = wdr_bound_run_method(signal,cfg,method,validationStream)
% 五种方法分别重新执行完整估计；最终一次精化及其J验收计入完整耗时。
totalTimer = tic;
timer = tic;
[wd,omega,tWd] = wdr_distribution(signal.x,cfg);
stage.wdSeconds = toc(timer);
timer = tic;
ridge = wdr_ridge(wd,omega);
stage.ridgeSeconds = toc(timer);
estimatorTimer = tic;
switch method
    case {1,5}
        coarse = wdr_estimate(signal.x,cfg.t,tWd,ridge,cfg.mList,cfg);
    case 2
        coarse = wdr_bound_estimate(tWd,ridge,cfg,'full',validationStream);
    case {3,4}
        coarse = wdr_bound_estimate(tWd,ridge,cfg,'bound',validationStream);
    otherwise
        error('wdr:bound:UnknownMethod','未知方法编号。');
end
stage.coarseEstimatorSeconds = toc(estimatorTimer);
stage.refinementSeconds = 0;
estimate = coarse;
refinement = struct('attempted',false,'valid',false,'usedRefinement',false, ...
    'coarseJ',NaN,'fineJ',NaN,'finalJ',NaN,'fineA',NaN,'fineB',NaN, ...
    'deltaA',NaN,'deltaB',NaN,'reusedCoarseJ',false,'refinementCount',0);
if method==4 || method==5
    timer = tic;
    knownCoarseJ = [];
    if method==5, knownCoarseJ = coarse.score; end
    [estimate,refinement] = wdr_oshea_finalize(signal.x,cfg.t,tWd,coarse, ...
        cfg.oshea.windowLength,knownCoarseJ);
    stage.refinementSeconds = toc(timer);
end
stage.estimatorSeconds = toc(estimatorTimer);
run.totalSeconds = toc(totalTimer);
run.estimate = estimate; run.stage = stage;
run.coarse = struct('a',coarse.a,'b',coarse.b,'score',coarse.score, ...
    'bestIteration',coarse.bestIteration);
run.refinement = refinement;
end
