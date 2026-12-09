function checks = verify_wdr_bound(cfg)
% 用户运行对比入口时执行的确定性核查；不作性能实验、不画图或存盘。
% 用独立逐点穷举评分核查公式、同分、误淘汰反例及缓存计算次数。
if nargin<1, cfg = wdr_bound_config; end
saved = rng; restore = onCleanup(@()rng(saved));
checks = struct;

%% 同分的所有候选都必须保留机会；不能因上界等于最好分而淘汰。
time = linspace(-0.5,0.5,9);
ridge = cfg.omegaGrid(140)*ones(size(time));
pairs = [1 2 3 4 5 6 7;9 8 7 6 9 8 9];
local = cfg; local.mList = size(pairs,2);
local.bound.initialFullCount = 2; local.bound.observationBlockSize = 4;
[full,bounded] = compare_case(time,ridge,local,pairs);
assert(full.bestIteration==1 && bounded.bestIteration==1 && ...
    bounded.score==numel(time) && bounded.diagnostics.scoreTerms==numel(pairs)/2*numel(time), ...
    '完全同分时必须保留原编号最小者，且不能虚报节约。');
checks.ties = true;
local.bound.initialFullCount = 100;
[~,allInitial] = compare_case(time,ridge,local,pairs);
assert(allInitial.diagnostics.completedCandidates==local.mList,'初始数量超过M时未正确裁剪。');
checks.smallCandidateSet = true;

%% 一条明确的主直线与若干外点直线，应能出现真实的安全拒绝。
local = cfg; local.omegaGrid = 0:400;
local.bound.thresholdBins = 0.25;
local.bound.initialFullCount = 1; local.bound.observationBlockSize = 3;
local.bound.promotionsPerRound = 0;
time = 0:11; ridge = [20+2*(0:7),170,80,250,130];
pairs = [1 9 9 10 10 11 1 2;8 10 11 11 12 12 7 6];
local.mList = size(pairs,2);
[~,bounded] = compare_case(time,ridge,local,pairs);
assert(bounded.bestIteration==1 && bounded.diagnostics.rejectedCandidates>0 && ...
    bounded.diagnostics.scoreTerms<local.mList*numel(time), ...
    '明确分离案例未产生预期的安全拒绝。');
checks.safeRejection = true;

%% 前两个验证点支持错误线，后四点支持另一条线；上界必须保护后来胜者。
local = cfg; local.omegaGrid = 0:100;
local.bound.initialFullCount = 1; local.bound.observationBlockSize = 2;
local.bound.promotionsPerRound = 0;
time = 1:6;
stream = RandStream('mt19937ar','Seed',local.bound.validationSeed);
order = randperm(stream,numel(time));
ridge = 100*ones(size(time)); ridge(order(1:2)) = 0;
pairs = [order(1) order(3) order(5);order(2) order(4) order(6)];
local.mList = size(pairs,2);
[full,bounded] = compare_case(time,ridge,local,pairs);
assert(full.bestIteration==2 && bounded.bestIteration==2 && ~bounded.rejected(2), ...
    '部分评分落后的最终胜者被错误淘汰。');
checks.comeback = true;

%% 最高分始终很低时，检查全部跳过，但评分、选优和拒绝集合保持不变。
local = cfg; local.omegaGrid = 0:200;
local.bound.thresholdBins = 0.25;
local.bound.initialFullCount = 1; local.bound.observationBlockSize = 3;
local.bound.promotionsPerRound = 0; local.bound.skipImpossibleComparisons = true;
time = 0:11; ridge = time.^2;
pairs = [1 2 3 4 5 6;12 11 10 9 8 7]; local.mList = size(pairs,2);
[~,bounded] = compare_case(time,ridge,local,pairs);
assert(bounded.score==2 && bounded.diagnostics.skippedBoundChecks>0 && ...
    bounded.diagnostics.executedBoundChecks==0 && ~any(bounded.rejected), ...
    '低分案例没有跳过必然无效的比较。');
checks.skipImpossibleComparisons = true;

%% 完整基准等于剩余点数时也不能严格拒绝，等号边界可以安全跳过。
local.bound.observationBlockSize = 3;
local.bound.tolerancePerPoint = 0;
time = 1:6; ridge = [0 0 0 20 70 150];
pairs = [1 4 5;3 5 6]; local.mList = size(pairs,2);
[~,bounded] = compare_case(time,ridge,local,pairs);
assert(bounded.score==3 && bounded.diagnostics.skippedBoundChecks>0 && ...
    bounded.diagnostics.executedBoundChecks==0, ...
    '完整基准等于剩余点数时未正确跳过比较。');
checks.skipEquality = true;

%% 同一轮：先跳过，补完候选提高基准后必须重新检查，并拒绝错误线。
local.bound.observationBlockSize = 6; local.bound.promotionsPerRound = 1;
time = 1:12;
stream = RandStream('mt19937ar','Seed',local.bound.validationSeed);
order = randperm(stream,numel(time));
ridge = zeros(size(time)); ridge(order(9:12)) = 100;
pairs = [order(9) order(1) order(11);order(10) order(2) order(12)];
local.mList = size(pairs,2);
[~,bounded] = compare_case(time,ridge,local,pairs);
assert(bounded.bestIteration==2 && bounded.rejected(3) && ...
    bounded.diagnostics.skippedBoundChecks>0 && bounded.diagnostics.executedBoundChecks>0 && ...
    bounded.diagnostics.rounds(1,3)==1, ...
    '补完候选提高基准后没有恢复同一轮的上界比较。');
checks.recheckAfterPromotion = true;
assert(isequal(saved,rng),'峰点评分核查改变了全局随机流。');
checks.independentRandomStream = true;
checks.passed = true;
fprintf('上界核查通过：独立穷举、同分、安全拒绝、跳过等价性与基准更新后复查。\n');
end

function [full,bounded] = compare_case(time,ridge,cfg,pairs)
first = RandStream('mt19937ar','Seed',cfg.bound.validationSeed);
second = RandStream('mt19937ar','Seed',cfg.bound.validationSeed);
full = wdr_bound_estimate(time,ridge,cfg,'full',first,pairs);
bounded = wdr_bound_estimate(time,ridge,cfg,'bound',second,pairs);
% 与关闭跳过的原上界流程对照，检查所有已有计算与拒绝决策完全相同。
originalCfg = cfg; originalCfg.bound.skipImpossibleComparisons = false;
third = RandStream('mt19937ar','Seed',cfg.bound.validationSeed);
original = wdr_bound_estimate(time,ridge,originalCfg,'bound',third,pairs);
assert(isequal(second.State,third.State) && ...
    bounded.bestIteration==original.bestIteration && bounded.score==original.score && ...
    isequal(bounded.rejected,original.rejected) && isequal(bounded.completed,original.completed) && ...
    isequaln(bounded.candidateScores,original.candidateScores) && ...
    isequal(bounded.diagnostics.evaluatedPointCounts,original.diagnostics.evaluatedPointCounts) && ...
    isequal(bounded.diagnostics.rounds,original.diagnostics.rounds), ...
    '跳过无效比较改变了原上界流程的计算、选优或拒绝结果。');
assert(isequal(first.State,second.State) && ...
    isequal(full.diagnostics.validationOrder,bounded.diagnostics.validationOrder), ...
    '验证随机流或排列不一致。');
% 独立逐候选、逐点计算，不复用主实现的批量评分或上界逻辑。
threshold = cfg.bound.thresholdBins*(cfg.omegaGrid(2)-cfg.omegaGrid(1));
oracle = zeros(1,size(pairs,2));
for h = 1:numel(oracle)
    i = pairs(1,h); j = pairs(2,h);
    a = (ridge(j)-ridge(i))/(time(j)-time(i)); b = ridge(i)-a*time(i);
    for o = 1:numel(time)
        residual = ridge(o)-(a*time(o)+b);
        oracle(h) = oracle(h)+max(0,1-(residual/threshold)^2);
    end
end
tolerance = bounded.diagnostics.scoreTolerance;
assert(max(abs(full.candidateScores-oracle))<=tolerance, ...
    '全量分块评分与独立逐点评分不一致。');
assert(full.bestIteration==bounded.bestIteration && abs(full.score-bounded.score)<=tolerance, ...
    '上界方法没有保持全量选优。');
assert(all(oracle(bounded.rejected)<=bounded.score+tolerance), ...
    '被拒绝集合中存在更高分模型。');
assert(bounded.diagnostics.scoreTerms==sum(bounded.diagnostics.evaluatedPointCounts) && ...
    bounded.diagnostics.scoreTerms<=numel(time)*size(pairs,2), ...
    '缓存计算次数错误。');
end
