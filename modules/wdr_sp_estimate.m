function estimate = wdr_sp_estimate(x,time,ridgeTime,ridge,cfg,pairs)
% 改进估计：原抽样和两点拟合 -> 建格统计C -> 前L及同分 -> 原始全样本J。
assert(isscalar(cfg.mList),'空间预筛对比入口使用单个M预算。');
m = cfg.mList; ridgeTime = ridgeTime(:).'; ridge = ridge(:).';
if nargin<6
    pairs = wdr_sample_pairs(numel(ridgeTime),m,cfg);
else
    assert(isequal(size(pairs),[2 m]) && all(pairs(:)==fix(pairs(:))) && ...
        all(pairs(:)>=1) && all(pairs(:)<=numel(ridgeTime)) && ...
        all(pairs(1,:)~=pairs(2,:)),'候选点对无效。');
end
first = pairs(1,:); second = pairs(2,:);
a = (ridge(second)-ridge(first))./(ridgeTime(second)-ridgeTime(first));
b = ridge(first)-a.*ridgeTime(first);
timer = tic;
grid = wdr_sp_grid(ridgeTime,ridge,cfg);
stage.gridSeconds = toc(timer);
timer = tic;
[counts,spatial] = wdr_sp_support(a,b,grid,cfg.sp.epsilon,cfg.sp.modelBlockSize);
stage.supportSeconds = toc(timer);
timer = tic;
[selected,cutoff] = wdr_sp_select(counts,cfg.sp.keepCount);
stage.selectionSeconds = toc(timer);
timer = tic;
% 复用原估计器的评分实现；每条保留线仍使用全部512个原始样本。
scored = wdr_estimate(x,time,ridgeTime,ridge,numel(selected),cfg,pairs(:,selected));
stage.coherentSeconds = toc(timer);
estimate.a = scored.a; estimate.b = scored.b; estimate.score = scored.score;
estimate.omega = scored.omega;
estimate.bestIteration = selected(scored.bestIteration);
estimate.bestPairs = pairs(:,estimate.bestIteration);
estimate.candidateA = a; estimate.candidateB = b; estimate.candidatePairs = pairs;
estimate.candidateScores = nan(1,m);
estimate.candidateScores(selected) = scored.candidateScores;
estimate.supportCounts = counts;
estimate.selectedCandidateIndices = selected;
estimate.retainedCount = numel(selected); estimate.supportCutoff = cutoff;
estimate.spatial = spatial; estimate.stage = stage;
end
