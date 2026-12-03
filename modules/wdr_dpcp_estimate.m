function estimate = wdr_dpcp_estimate(x,time,ridgeTime,ridge,mList,cfg,pairs)
% 原候选全样本J + 历史最优触发DPCP + 末次有效重估的单次J判决。
% 复用基线的分块评分与候选序列；DPCP不消耗随机数，不删除原候选。
if nargin<7
    base = wdr_estimate(x,time,ridgeTime,ridge,mList,cfg);
else
    base = wdr_estimate(x,time,ridgeTime,ridge,mList,cfg,pairs);
end
estimate = base;
stats = struct('localAttempts',0,'innerIterations',0,'backtrackEvaluations',0, ...
    'extraScoreEvaluations',0,'acceptedRefinements',0,'totalInliers',0);
trace = struct('candidateIndex',{},'inlierCount',{},'iterations',{}, ...
    'backtrackEvaluations',{},'initialObjective',{},'finalObjective',{}, ...
    'rawScore',{},'refinedScore',{},'accepted',{},'reason',{});
if ~cfg.dpcp.enabled || cfg.dpcp.maxLocalAttempts==0 || cfg.dpcp.maxIterations==0
    estimate.dpcp = stats; estimate.localTrace = trace;
    estimate.bestWasRefined = false(size(base.a));
    return;
end
data = wdr_dpcp_prepare(ridgeTime,ridge,cfg);
maxM = numel(base.candidateA); mList = mList(:).';
aPrefix = zeros(1,maxM); bPrefix = zeros(1,maxM);
scorePrefix = zeros(1,maxM); iterationPrefix = zeros(1,maxM);
refinedPrefix = false(1,maxM);
bestScore = -Inf; bestA = 0; bestB = 0; bestIteration = 0; bestRefined = false;
xColumn = x(:); time = time(:).';
for m = 1:maxM
    rawScore = base.candidateScores(m);
    if rawScore>bestScore
        % 先保存原候选；即使几何目标下降，重估也不能覆盖更高的原J。
        bestA = base.candidateA(m); bestB = base.candidateB(m);
        bestScore = rawScore; bestIteration = m; bestRefined = false;
        if stats.localAttempts<cfg.dpcp.maxLocalAttempts
            stats.localAttempts = stats.localAttempts+1;
            fitted = wdr_dpcp_refine(bestA,bestB,data);
            stats.innerIterations = stats.innerIterations+fitted.iterations;
            stats.backtrackEvaluations = stats.backtrackEvaluations+fitted.backtrackEvaluations;
            stats.totalInliers = stats.totalInliers+fitted.inlierCount;
            refinedScore = NaN; accepted = false;
            if fitted.valid && fitted.changed
                phase = 0.5*fitted.a*(time.^2)+fitted.b*time;
                refinedScore = abs(exp(-1j*phase)*xColumn);
                stats.extraScoreEvaluations = stats.extraScoreEvaluations+1;
                if refinedScore>bestScore
                    bestA = fitted.a; bestB = fitted.b;
                    bestScore = refinedScore; bestRefined = true; accepted = true;
                    stats.acceptedRefinements = stats.acceptedRefinements+1;
                end
            end
            record = struct('candidateIndex',m,'inlierCount',fitted.inlierCount, ...
                'iterations',fitted.iterations,'backtrackEvaluations',fitted.backtrackEvaluations, ...
                'initialObjective',fitted.initialObjective,'finalObjective',fitted.finalObjective, ...
                'rawScore',rawScore,'refinedScore',refinedScore, ...
                'accepted',accepted,'reason',fitted.reason);
            trace(end+1) = record; %#ok<AGROW> 最多maxLocalAttempts条。
        end
    end
    aPrefix(m) = bestA; bPrefix(m) = bestB; scorePrefix(m) = bestScore;
    iterationPrefix(m) = bestIteration; refinedPrefix(m) = bestRefined;
end
estimate.a = aPrefix(mList); estimate.b = bPrefix(mList);
estimate.score = scorePrefix(mList); estimate.bestIteration = iterationPrefix(mList);
estimate.bestPairs = base.candidatePairs(:,estimate.bestIteration);
estimate.bestWasRefined = refinedPrefix(mList);
estimate.aHatPrefix = aPrefix; estimate.bHatPrefix = bPrefix;
estimate.bestScorePrefix = scorePrefix;
estimate.omega = ridgeTime(:)*estimate.a+ones(numel(ridgeTime),1)*estimate.b;
estimate.dpcp = stats; estimate.localTrace = trace;
end
