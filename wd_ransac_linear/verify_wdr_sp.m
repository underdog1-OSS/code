function checks = verify_wdr_sp(cfg)
% 检查保守筛点、同分选择、全候选退化、评分一致性及配对随机流。
if nargin<1, cfg = wdr_sp_config; end
saved = rng; restore = onCleanup(@()rng(saved)); %#ok<NASGU>
rng(317);
ridge = cfg.omegaGrid(randi(numel(cfg.omegaGrid),1,numel(cfg.tWd)));
a = [0 -800 800 -1e5 1e5 randn(1,37)*400];
b = [cfg.omegaGrid(1) cfg.omegaGrid(end) 0 20 -20 randn(1,37)*200];
epsilon = 2*diff(cfg.omegaGrid(1:2));
% 覆盖严格阈值、正负斜率、零斜率、端点、非整除频率分组和单点时间格。
a = [a 0 0]; b = [b ridge(1)-epsilon ridge(end)+epsilon];
expected = sum(abs(ridge(:).'-(a(:)*cfg.tWd+b(:)))<epsilon,2);
for timeCells = [1 16 numel(cfg.tWd)]
    for frequencyGroup = [1 4 7]
        testCfg = cfg; testCfg.sp.timeCells = timeCells;
        testCfg.sp.frequencyGroupSize = frequencyGroup;
        grid = wdr_sp_grid(cfg.tWd,ridge,testCfg);
        [actual,spatial] = wdr_sp_support(a,b,grid,epsilon,13);
        assert(isequal(actual,expected),'网格筛选遗漏了一致点或重复计数。');
        assert(all(spatial.potentialCounts>=actual) && ...
            spatial.testedResiduals<=spatial.fullResiduals,'保守上界或筛点统计不正确。');
    end
end
checks.exactSpatialSupport = true;
[selected,cutoff] = wdr_sp_select([1 4 4 2 4 0],2);
assert(isequal(selected,[2 3 5]) && cutoff==4,'截止处同分保留规则错误。');
assert(isequal(wdr_sp_select(ones(9,1),2),1:9),'全同分时必须保留全部候选。');
assert(isequal(wdr_sp_select((1:9).',20),1:9),'L大于M时必须保留全部候选。');
checks.cutoffTies = true;
small = cfg; small.mList = 53; small.sp.keepCount = 53;
signal = wdr_generate_lfm(small,-5,[120 -30]);
[wd,omega,tWd] = wdr_distribution(signal.x,small);
ridge = wdr_ridge(wd,omega);
pairs = wdr_sample_pairs(numel(tWd),small.mList,small);
baseline = wdr_estimate(signal.x,small.t,tWd,ridge,small.mList,small,pairs);
improved = wdr_sp_estimate(signal.x,small.t,tWd,ridge,small,pairs);
assert(isequal(baseline.candidateScores,improved.candidateScores) && ...
    baseline.bestIteration==improved.bestIteration && ...
    baseline.a==improved.a && baseline.b==improved.b,'L=M时未完全退化为基线。');
checks.allCandidatesMatchesBaseline = true;
small.sp.keepCount = 7;
improved = wdr_sp_estimate(signal.x,small.t,tWd,ridge,small,pairs);
selected = improved.selectedCandidateIndices;
assert(max(abs(improved.candidateScores(selected)-baseline.candidateScores(selected)))<1e-10, ...
    '筛选后J与基线全样本评分不一致。');
tied = wdr_sp_estimate(zeros(size(signal.x)),small.t,tWd,ridge,small,pairs);
assert(tied.bestIteration==min(tied.selectedCandidateIndices),'J同分未保留最早原候选。');
checks.coherentScoreAndTieOrder = true;
small.trials = 2; small.snrDb = [-5 5]; small.showProgress = false;
small.saveResults = false; small.warmup = false;
comparison = wdr_sp_compare(small);
reference = wdr_monte_carlo(small);
assert(isequal(comparison.trueA,reference.trueA) && ...
    isequal(comparison.trueB,reference.trueB) && ...
    isequal(comparison.estimatedA(:,:,1),reference.estimatedA(:,:,1)) && ...
    isequal(comparison.estimatedB(:,:,1),reference.estimatedB(:,:,1)) && ...
    isequal(comparison.ifError(:,:,1),reference.ransacError(:,:,1)) && ...
    isequal(comparison.finalRngState,reference.finalRngState), ...
    '配对实验改变了原基线结果或跨SNR连续随机流。');
replay = wdr_sp_replay(comparison,2,2);
assert(replay.matchesSaved,'保存的随机状态不能重放原试验。');
checks.pairedBaselineAndReplay = true;
checks.passed = true;
fprintf('改进版检查通过：空间筛点、截止同分、全候选退化、原J评分和配对重放。\n');
end
