function estimate = wdr_bound_estimate(ridgeTime,ridge,cfg,mode,validationStream,pairs)
% 固定候选集上的有界峰点评分；full为全量，bound为安全上界提前拒绝。
% 不使用原始复样本、WD峰值幅度、真值、LO、WLS或预先点可靠性。
% 所有完整分数使用相同的峰点排列和分块求和顺序；已算贡献不重复算。
ridgeTime = ridgeTime(:).'; ridge = ridge(:).';
validateattributes(ridgeTime,{'numeric'},{'real','finite','vector','nonempty'});
validateattributes(ridge,{'numeric'},{'real','finite','vector','nonempty'});
assert(numel(ridgeTime)==numel(ridge) && numel(unique(ridgeTime))==numel(ridgeTime), ...
    '峰点数量不一致或时间重复。');
validateattributes(cfg.mList,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.scoreBlockSize,{'numeric'},{'scalar','integer','positive','finite'});
assert(any(strcmp(mode,{'full','bound'})),'mode只能为full或bound。');
options = cfg.bound;
validateattributes(options.thresholdBins,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(options.observationBlockSize,{'numeric'},{'scalar','integer','finite','positive'});
validateattributes(options.initialFullCount,{'numeric'},{'scalar','integer','finite','positive'});
validateattributes(options.promotionsPerRound,{'numeric'},{'scalar','integer','finite','nonnegative'});
validateattributes(options.tolerancePerPoint,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(options.skipImpossibleComparisons,{'logical'},{'scalar'});
grid = cfg.omegaGrid(:);
assert(numel(grid)>=2 && all(isfinite(grid)) && all(diff(grid)>0), ...
    '角频率网格必须有限且严格递增。');
spacing = diff(grid);
assert(max(abs(spacing-spacing(1)))<=1e-10*max(1,abs(spacing(1))), ...
    '按频率格设置tau需要等间隔网格。');
threshold = options.thresholdBins*spacing(1);
assert(isfinite(threshold) && threshold>0,'评分宽度tau必须有限且大于0。');
nPoints = numel(ridge); nCandidates = cfg.mList;
if nargin<5 || isempty(validationStream)
    validationStream = RandStream('mt19937ar','Seed',options.validationSeed);
end
assert(isa(validationStream,'RandStream'),'验证排列需要独立RandStream。');
if nargin<6 || isempty(pairs)
    pairs = wdr_sample_pairs(nPoints,nCandidates,cfg);
end
assert(isequal(size(pairs),[2 nCandidates]) && all(pairs(:)==fix(pairs(:))) && ...
    all(pairs(:)>=1) && all(pairs(:)<=nPoints) && all(pairs(1,:)~=pairs(2,:)), ...
    '候选点对的维度、编号或重复时间检查失败。');
first = pairs(1,:); second = pairs(2,:);
a = (ridge(second)-ridge(first))./(ridgeTime(second)-ridgeTime(first));
b = ridge(first)-a.*ridgeTime(first);
assert(all(isfinite(a)) && all(isfinite(b)),'候选直线参数非有限。');
order = randperm(validationStream,nPoints);
pointTime = ridgeTime(order); pointOmega = ridge(order);
partial = zeros(1,nCandidates); evaluated = zeros(1,nCandidates);
fullScores = nan(1,nCandidates); completed = false(1,nCandidates);
rejected = false(1,nCandidates); rejectedUpper = nan(1,nCandidates);
bestScore = -Inf; bestIndex = 0;
tolerance = options.tolerancePerPoint*nPoints;
scoreTerms = 0; promotions = 0;
skippedBoundChecks = 0; executedBoundChecks = 0;
maxRounds = ceil(nPoints/options.observationBlockSize);
rounds = zeros(maxRounds,5); roundCount = 0;
if strcmp(mode,'full')
    complete(1:nCandidates);
else
    complete(1:min(options.initialFullCount,nCandidates));
    k = 0;
    while k<nPoints
        active = find(~completed & ~rejected);
        if isempty(active), break; end
        last = min(k+options.observationBlockSize,nPoints);
        accumulate(active,k+1,last);
        k = last; rejectedBefore = sum(rejected); promotedThisRound = 0;
        if k==nPoints
            complete(active);
        else
            reject_by_bound(k);
            for promotion = 1:options.promotionsPerRound
                active = find(~completed & ~rejected);
                if isempty(active), break; end
                % active按原编号递增；相同部分分数优先原编号较小者。
                [~,position] = max(partial(active));
                complete(active(position));
                promotions = promotions+1;
                promotedThisRound = promotedThisRound+1;
                reject_by_bound(k);
            end
        end
        roundCount = roundCount+1;
        rounds(roundCount,:) = [k,sum(~completed & ~rejected), ...
            sum(rejected)-rejectedBefore,promotedThisRound,bestScore];
    end
end
assert(bestIndex>=1 && all(completed | rejected), ...
    '算法结束时仍有候选未经完整评分或安全拒绝。');
assert(scoreTerms==sum(evaluated) && scoreTerms<=nCandidates*nPoints, ...
    '峰点贡献被重复计算或计算量统计不一致。');
upper = partial+(nPoints-evaluated);
upper(completed) = fullScores(completed);
estimate.a = a(bestIndex); estimate.b = b(bestIndex);
estimate.omega = (estimate.a*ridgeTime+estimate.b).';
estimate.score = bestScore; estimate.bestIteration = bestIndex;
estimate.bestPairs = pairs(:,bestIndex); estimate.mList = cfg.mList;
estimate.candidatePairs = pairs; estimate.candidateA = a; estimate.candidateB = b;
% 被拒绝候选的完整分数未知，保留NaN；不能把其部分分数冒充完整分数。
estimate.candidateScores = fullScores;
estimate.candidatePartialScores = partial;
estimate.candidateScoreUpperBounds = upper;
estimate.completed = completed; estimate.rejected = rejected;
estimate.scoreType = 'bounded_peak_score';
estimate.diagnostics.mode = mode;
estimate.diagnostics.threshold = threshold;
estimate.diagnostics.frequencySpacing = spacing(1);
estimate.diagnostics.scoreTolerance = tolerance;
estimate.diagnostics.validationOrder = order;
estimate.diagnostics.evaluatedPointCounts = evaluated;
estimate.diagnostics.scoreTerms = scoreTerms;
estimate.diagnostics.fullScoreTerms = nCandidates*nPoints;
estimate.diagnostics.savedFraction = 1-scoreTerms/(nCandidates*nPoints);
estimate.diagnostics.completedCandidates = sum(completed);
estimate.diagnostics.rejectedCandidates = sum(rejected);
estimate.diagnostics.rejectedUpperBounds = rejectedUpper;
estimate.diagnostics.promotions = promotions;
% 次数按整批上界检查的调用统计；补完候选后可能在同一轮再次调用。
estimate.diagnostics.skippedBoundChecks = skippedBoundChecks;
estimate.diagnostics.executedBoundChecks = executedBoundChecks;
estimate.diagnostics.roundColumns = {'peakCount','active','newlyRejected','promoted','bestFullScore'};
estimate.diagnostics.rounds = rounds(1:roundCount,:);

    function accumulate(ids,startPoint,endPoint)
        if isempty(ids) || startPoint>endPoint, return; end
        assert(all(evaluated(ids)==startPoint-1),'候选的评分前缀不连续。');
        for pointStart = startPoint:options.observationBlockSize:endPoint
            pointEnd = min(pointStart+options.observationBlockSize-1,endPoint);
            columns = pointStart:pointEnd;
            for candidateStart = 1:cfg.scoreBlockSize:numel(ids)
                local = candidateStart:min(candidateStart+cfg.scoreBlockSize-1,numel(ids));
                selected = ids(local);
                prediction = a(selected).'.*pointTime(columns)+b(selected).';
                residual = pointOmega(columns)-prediction;
                contribution = max(0,1-(residual./threshold).^2);
                partial(selected) = partial(selected)+sum(contribution,2).';
                evaluated(selected) = pointEnd;
                scoreTerms = scoreTerms+numel(selected)*numel(columns);
            end
        end
    end

    function complete(ids)
        if isempty(ids), return; end
        assert(~any(completed(ids) | rejected(ids)),'完整评分候选被重复使用。');
        firstPoint = evaluated(ids(1))+1;
        assert(all(evaluated(ids)==firstPoint-1),'补全候选具有不同前缀。');
        accumulate(ids,firstPoint,nPoints);
        fullScores(ids) = partial(ids); completed(ids) = true;
        [value,position] = max(fullScores(ids));
        index = ids(position);
        if value>bestScore || (value==bestScore && index<bestIndex)
            bestScore = value; bestIndex = index;
        end
    end

    function reject_by_bound(peakCount)
        remainingPoints = nPoints-peakCount;
        % 每个部分分数非负，上界至少为remainingPoints。
        % 严格拒绝门限不超过这个下限时，整批候选都不可能被拒绝。
        % 每次调用都重新判断，补完候选提高bestScore后仍可执行本轮比较。
        if options.skipImpossibleComparisons && bestScore-tolerance<=remainingPoints
            skippedBoundChecks = skippedBoundChecks+1;
            return;
        end
        executedBoundChecks = executedBoundChecks+1;
        active = find(~completed & ~rejected);
        bounds = partial(active)+remainingPoints;
        drop = active(bounds<bestScore-tolerance);
        rejected(drop) = true;
        rejectedUpper(drop) = partial(drop)+remainingPoints;
    end
end
