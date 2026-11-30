function estimate = wdr_gc_estimate(x,time,ridgeTime,ridge,cfg,pairs)
% 原WD-RANSAC全部M轮结束后，只对最终最好轨迹做一次图割和一次WLS。
% 保留原始取峰、全局随机候选和全信号相干得分J；不做内层随机抽样。
% 图割选点后，采用相对原候选残差的双平方权重，支持范围为2*tau。
% 至少三个正权重且时间不同的点才尝试重估；最终只接受严格更高的J。
validateattributes(cfg.mList,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.gcTau,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(cfg.gcBeta,{'numeric'},{'scalar','real','nonnegative','finite'});
x = x(:); time = time(:); ridgeTime = ridgeTime(:); ridge = ridge(:);
assert(numel(ridgeTime)==numel(ridge) && all(diff(ridgeTime)>0), ...
    'wdr:GcTimes','峰点必须按严格递增的时刻排列。');

if nargin<6 || isempty(pairs)
    raw = wdr_estimate(x,time,ridgeTime,ridge,cfg.mList,cfg);
else
    raw = wdr_estimate(x,time,ridgeTime,ridge,cfg.mList,cfg,pairs);
end
% 先完整保留原结果。任何退化、无改善或无效评分都直接回退至它。
estimate = raw;
estimate.rawBestA = raw.a;
estimate.rawBestB = raw.b;
estimate.rawBestScore = raw.score;
estimate.outputFromGc = false;
estimate.gcGraphCount = 1;
estimate.gcFitCount = 0;
estimate.gcAcceptedCount = 0;
estimate.additionalScoreCount = 0;
estimate.totalScoreCount = cfg.mList;
estimate.gcCandidateA = NaN;
estimate.gcCandidateB = NaN;
estimate.gcCandidateScore = NaN;

signedResidual = ridge-(raw.a*ridgeTime+raw.b);
[isInlier,graph] = wdr_gc_labels(signedResidual,cfg.gcTau,cfg.gcBeta);
estimate.gcInlierMask = isInlier;
estimate.gcSelectedCount = nnz(isInlier);
estimate.gcGraph = graph;

% 一次性权重均相对于原始最好轨迹计算，不累计、不迭代更新。
normalizedResidual = abs(signedResidual)/(2*cfg.gcTau);
active = isInlier & normalizedResidual<1;
weights = zeros(size(ridge));
weights(active) = (1-normalizedResidual(active).^2).^2;
estimate.gcWeights = weights;
estimate.gcPositiveWeightCount = nnz(weights>0);
estimate.gcFit = struct('applied',false,'reason','有效时刻不足三个。', ...
    'positivePointCount',nnz(weights>0));
if nnz(weights>0)<3 || numel(unique(ridgeTime(weights>0)))<3
    return;
end

% 复用已有的中心化、缩放WLS求解器，避免直接求法方程。
[aGc,bGc,fit] = wdr_weighted_line_fit(ridgeTime,ridge,weights);
estimate.gcFit = fit;
if ~fit.applied
    return;
end
estimate.gcFitCount = 1;
estimate.gcCandidateA = aGc;
estimate.gcCandidateB = bGc;
% 与原WD-RANSAC完全相同：使用全部原始复信号样本，不使用真值。
scoreGc = abs(x.'*exp(-1j*(time.^2/2*aGc+time*bGc)));
estimate.gcCandidateScore = scoreGc;
estimate.additionalScoreCount = 1;
estimate.totalScoreCount = cfg.mList+1;
if isfinite(scoreGc) && scoreGc>raw.score
    estimate.a = aGc;
    estimate.b = bGc;
    estimate.score = scoreGc;
    estimate.omega = ridgeTime*aGc+bGc;
    estimate.outputFromGc = true;
    estimate.gcAcceptedCount = 1;
end
% bestIteration/bestPairs仍表示局部处理所起始的原始两点候选。
end
