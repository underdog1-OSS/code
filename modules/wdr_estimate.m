function estimate = wdr_estimate(x,time,ridgeTime,ridge,mList,cfg,pairs)
% 估计模块：两点建线、全部原始样本相干评分、同一候选序列的前缀最优。
% 这是原始WD-RANSAC，不执行LO、精化、WLS、局部反馈或提前终止。
xColumn = x(:); time = time(:).'; ridgeTime = ridgeTime(:).'; ridge = ridge(:).';
mList = mList(:).';
validateattributes(mList,{'numeric'},{'vector','integer','positive','finite','nonempty'});
assert(numel(time)==numel(xColumn) && numel(ridgeTime)==numel(ridge), ...
    '信号、时间及峰点维度不一致。');
maxM = max(mList);
if nargin<7
    pairs = wdr_sample_pairs(numel(ridgeTime),maxM,cfg);
else
    assert(isequal(size(pairs),[2 maxM]) && all(pairs(:)==fix(pairs(:))) && ...
        all(pairs(:)>=1) && all(pairs(:)<=numel(ridgeTime)) && ...
        all(pairs(1,:)~=pairs(2,:)), '点对的维度、编号或时间重复检查失败。');
end
first = pairs(1,:); second = pairs(2,:);
a = (ridge(second)-ridge(first))./(ridgeTime(second)-ridgeTime(first));
b = ridge(first)-a.*ridgeTime(first);
scores = zeros(1,maxM);
for blockIndex = 1:ceil(maxM/cfg.scoreBlockSize)
    start = (blockIndex-1)*cfg.scoreBlockSize+1;
    finish = min(blockIndex*cfg.scoreBlockSize,maxM);
    aBlock = a(start:finish).'; bBlock = b(start:finish).';
    phase = 0.5*aBlock*(time.^2)+bBlock*time;
    blockScores = abs(exp(-1j*phase)*xColumn);
    scores(start:finish) = blockScores.';
end
aPrefix = zeros(1,maxM); bPrefix = zeros(1,maxM);
scorePrefix = zeros(1,maxM); iterationPrefix = zeros(1,maxM);
bestScore = -Inf; bestA = 0; bestB = 0; bestIteration = 0;
for m = 1:maxM
    if scores(m)>bestScore
        bestScore = scores(m); bestA = a(m); bestB = b(m); bestIteration = m;
    end
    aPrefix(m) = bestA; bPrefix(m) = bestB;
    scorePrefix(m) = bestScore; iterationPrefix(m) = bestIteration;
end
estimate.a = aPrefix(mList); estimate.b = bPrefix(mList);
estimate.score = scorePrefix(mList);
estimate.bestIteration = iterationPrefix(mList);
estimate.bestPairs = pairs(:,estimate.bestIteration);
estimate.mList = mList;
estimate.omega = zeros(numel(ridgeTime),numel(mList));
for k = 1:numel(mList)
    estimate.omega(:,k) = (estimate.a(k)*ridgeTime+estimate.b(k)).';
end
estimate.candidateA = a; estimate.candidateB = b; estimate.candidateScores = scores;
estimate.candidatePairs = pairs;
estimate.aHatPrefix = aPrefix; estimate.bHatPrefix = bPrefix;
estimate.bestScorePrefix = scorePrefix;
end
