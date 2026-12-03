function checks = verify_wdr_dpcp(cfg)
% 检查基线退化、几何下降、J接受保护、预算、随机流及单图双子图。
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir),'modules'));
if nargin<1, cfg = wdr_dpcp_config; end
saved = rng; restore = onCleanup(@()rng(saved)); %#ok<NASGU>
checks = struct;
rng(391);
small = cfg; small.mList = 53; small.showProgress = false;
small.saveResults = false; small.warmup = false;
signal = wdr_generate_lfm(small,-5,[120 -30]);
[wd,omega,tWd] = wdr_distribution(signal.x,small);
ridge = wdr_ridge(wd,omega);
pairs = wdr_sample_pairs(numel(tWd),small.mList,small);
budgets = [1 17 small.mList];
baseline = wdr_estimate(signal.x,small.t,tWd,ridge,budgets,small,pairs);

%% 关闭LO或将预算置零时，应严格退化为原基线，覆盖前缀预算输出。
off = small; off.dpcp.enabled = false;
disabled = wdr_dpcp_estimate(signal.x,small.t,tWd,ridge,budgets,off,pairs);
assert(isequal(disabled.a,baseline.a) && isequal(disabled.b,baseline.b) && ...
    isequal(disabled.score,baseline.score),'关闭LO后未严格退化为基线。');
zero = small; zero.dpcp.maxLocalAttempts = 0;
disabled = wdr_dpcp_estimate(signal.x,small.t,tWd,ridge,budgets,zero,pairs);
assert(isequal(disabled.bestScorePrefix,baseline.bestScorePrefix) && ...
    disabled.dpcp.localAttempts==0,'零LO预算未严格退化为基线。');
checks.disabledMatchesBaseline = true;

%% 直接构造含错误峰的局部数据，检验几何目标下降及退化输入处理。
knownRidge = 80*tWd+20+0.4*sin(1:numel(tWd));
knownRidge(30) = knownRidge(30)+100;
data = wdr_dpcp_prepare(tWd,knownRidge,small);
fitted = wdr_dpcp_refine(75,20.2,data);
assert(fitted.valid && fitted.changed && fitted.iterations>0 && ...
    fitted.finalObjective<fitted.initialObjective,'局部几何目标没有得到有效下降。');
assert(fitted.iterations<=small.dpcp.maxIterations && ...
    fitted.backtrackEvaluations<=small.dpcp.maxIterations*small.dpcp.maxBacktracks, ...
    '内层迭代或回溯超过预算。');
few = data; few.threshold = 1e-12;
degenerate = wdr_dpcp_refine(0,1e6,few);
assert(~degenerate.valid && ~degenerate.changed && degenerate.iterations==0, ...
    '不足一致点时未跳过局部优化。');
zeroIterations = data; zeroIterations.options.maxIterations = 0;
unchanged = wdr_dpcp_refine(75,20.2,zeroIterations);
assert(unchanged.a==75 && unchanged.b==20.2 && ~unchanged.changed, ...
    '零迭代仍然改变了原候选参数。');
checks.geometryAndDegeneracy = true;

%% 各前缀J不低于基线，且DPCP不额外消耗随机数。
state = rng;
improved = wdr_dpcp_estimate(signal.x,small.t,tWd,ridge,budgets,small,pairs);
assert(isequal(state,rng),'DPCP消耗了额外随机数。');
assert(all(improved.bestScorePrefix>=baseline.bestScorePrefix), ...
    '某个前缀的J低于相同候选序列的基线。');
assert(improved.dpcp.localAttempts<=small.dpcp.maxLocalAttempts && ...
    improved.dpcp.extraScoreEvaluations<=improved.dpcp.localAttempts && ...
    improved.dpcp.innerIterations<=improved.dpcp.localAttempts*small.dpcp.maxIterations, ...
    '局部尝试、额外J或内层迭代超预算。');
checks.scoreAndBudgets = true;

%% 几何上更好的线却有更差J时，必须保留原候选，不与旧历史值误比较。
guard = small; guard.dpcp.maxLocalAttempts = 1;
trueB = 30; x = exp(1j*trueB*guard.t);
biasedRidge = ones(size(tWd))*(trueB+1);
biasedRidge([1 end]) = trueB;
rawPair = [1;numel(tWd)];
retained = wdr_dpcp_estimate(x,guard.t,tWd,biasedRidge,1,guard,rawPair);
assert(retained.dpcp.extraScoreEvaluations==1 && ...
    retained.dpcp.acceptedRefinements==0 && retained.a==0 && retained.b==trueB && ...
    abs(retained.score-numel(x))<1e-8, ...
    'J较差的几何重估覆盖了更好的原候选。');
checks.rawCandidateRetained = true;

%% J同分时保留第一个候选；始终使用全部原始信号计算J。
tied = wdr_dpcp_estimate(zeros(size(x)),guard.t,tWd,biasedRidge,1,guard,rawPair);
assert(tied.bestIteration==1 && tied.score==0 && ~tied.bestWasRefined, ...
    'J同分接受规则不正确。');
checks.tieAndAllSamples = true;

%% 配对对比中的基线须复现原Monte Carlo，包括跨SNR连续随机流。
small.trials = 2; small.snrDb = [-5 5];
comparison = wdr_dpcp_compare(small);
reference = wdr_monte_carlo(small);
assert(isequal(comparison.trueA,reference.trueA) && ...
    isequal(comparison.trueB,reference.trueB) && ...
    isequal(comparison.estimatedA(:,:,1),reference.estimatedA(:,:,1)) && ...
    isequal(comparison.estimatedB(:,:,1),reference.estimatedB(:,:,1)) && ...
    isequal(comparison.ifError(:,:,1),reference.ransacError(:,:,1)) && ...
    isequal(comparison.finalRngState,reference.finalRngState), ...
    '配对实验改变了原基线结果或连续随机流。');
checks.pairedRandomStream = true;

%% 仅检查自己的不可见figure，避免清除或关闭用户已有结果图。
fig = figure('Visible','off','HandleVisibility','off');
closeFigure = onCleanup(@()close(fig)); %#ok<NASGU>
returned = wdr_dpcp_plot(comparison,'off',fig);
axesFound = findall(returned,'Type','axes');
assert(isscalar(returned) && returned==fig && numel(axesFound)==2, ...
    '最终输出必须是一个figure中的两个子图。');
for k = 1:numel(axesFound)
    assert(numel(findall(axesFound(k),'Type','line'))==2,'每个子图必须包含两种方法。');
end
checks.oneFigureTwoPanels = true;
checks.passed = true;
fprintf('DPCP-LO检查通过：基线退化、几何下降、原候选保护、预算、随机流和单图双子图。\n');
end
