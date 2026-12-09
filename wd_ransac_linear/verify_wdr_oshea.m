function checks = verify_wdr_oshea(cfg)
% 用户运行入口时核查精化符号、窗口对齐、最后一次精化和相干J验收。
% 不运行Monte Carlo、不画图、不存盘；本函数本身不消耗随机数。
if nargin<1, cfg = wdr_bound_config; end
saved = rng;
time = cfg.t(:); ridgeTime = cfg.tWd(:);
aTrue = 220; bTrue = -70;
x = exp(1j*(0.5*aTrue*time.^2+bTrue*time+0.7));
checks = struct;

% 不平滑时，已知二次残余相位的系数应精确恢复；也检查多列候选互不混合。
[a,b] = wdr_oshea_refine(x,time,[aTrue+3 aTrue-2],[bTrue-0.4 bTrue+0.3],1);
assert(max(abs(a-aTrue))<1e-8 && max(abs(b-bTrue))<1e-8, ...
    'O''Shea系数增量的符号、二次项系数或多候选维度错误。');
checks.coefficients = true;
[a,b,detail] = wdr_oshea_refine(x,time,aTrue,bTrue+0.4,cfg.oshea.windowLength);
assert(abs(a-aTrue)<1e-8 && abs(b-bTrue)<1e-8 && ...
    numel(detail.fitIndices)==numel(time)-cfg.oshea.windowLength+1, ...
    '完整居中移动平均的时间对齐或端点处理错误。');
checks.centeredWindow = true;

% 峰点分数不作为最终J；不传粗J时必须独立计算，且只精化传入的胜者一次。
coarse = struct('a',aTrue+3,'b',bTrue-0.4,'score',123, ...
    'bestIteration',7,'bestPairs',[20;180]);
[estimate,info] = wdr_oshea_finalize(x,time,ridgeTime,coarse,1);
manualCoarseJ = abs(sum(x.*exp(-1j*(0.5*coarse.a*time.^2+coarse.b*time))));
manualFineJ = abs(sum(x.*exp(-1j*(0.5*info.fineA*time.^2+info.fineB*time))));
manualFinalJ = abs(sum(x.*exp(-1j*(0.5*estimate.a*time.^2+estimate.b*time))));
assert(info.usedRefinement && ~info.reusedCoarseJ && info.refinementCount==1 && ...
    abs(estimate.a-aTrue)<1e-8 && abs(estimate.b-bTrue)<1e-8 && ...
    abs(info.coarseJ-manualCoarseJ)<1e-10 && abs(info.fineJ-manualFineJ)<1e-10 && ...
    abs(estimate.score-manualFinalJ)<1e-10 && estimate.coarseSelectionScore==coarse.score && ...
    estimate.bestIteration==coarse.bestIteration && isequal(estimate.bestPairs,coarse.bestPairs), ...
    '最终精化来源、峰点评分/J区分或返回参数对应的相干评分错误。');
checks.finalWinnerOnly = true;

% 原J父方法复用已知粗J，应得到相同的最终精化结果。
[reused,reusedInfo] = wdr_oshea_finalize(x,time,ridgeTime,coarse,1,manualCoarseJ);
assert(reusedInfo.reusedCoarseJ && reused.a==estimate.a && reused.b==estimate.b && ...
    reused.score==estimate.score,'复用粗模型J改变了最终精化结果。');
checks.reuseCoarseJ = true;

% 精化前后J都为0时严格保留粗模型，覆盖“不提高就不接受”的分支。
[tied,tieInfo] = wdr_oshea_finalize(zeros(size(x)),time,ridgeTime,coarse,1);
assert(~tieInfo.usedRefinement && tied.a==coarse.a && tied.b==coarse.b && tied.score==0, ...
    '精化前后J相等时没有保留粗模型。');
checks.keepCoarseOnTie = true;
assert(isequal(saved,rng),'O''Shea精化或验收改变了全局随机流。');
checks.independentRandomStream = true;
checks.passed = true;
fprintf('O''Shea核查通过：系数、窗口对齐、最终一次精化、J验收与随机流。\n');
end
