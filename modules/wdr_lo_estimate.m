function estimate = wdr_lo_estimate(x,time,ridgeTime,ridge,amplitude,cfg,pairs)
% 师兄稿件第2.3节：历史最优触发、一致点双权重、一次WLS重估。
% 所有随机候选仍来自全局峰点，局部优化不改变后续抽样来源。
% 原始候选继续调用wdr_estimate分块评分；仅扫描得分较高的候选做额外处理。
% 每次权重由当前候选的幅度和残差重新计算，不使用历史累计权重。
% 严格采用图1顺序：先记录进入本轮前的历史J，不提前更新它；
% 重估J高于这个历史J就接受重估，否则保留当前原候选，最后更新历史J。
% 因而重估J可以低于本轮原候选J；这里不能再添加“保留二者较高J”的规则。
x = x(:); time = time(:); ridgeTime = ridgeTime(:);
ridge = ridge(:); amplitude = amplitude(:);
M = cfg.mList; tau = cfg.loTau;
validateattributes(M,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(tau,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(amplitude,{'numeric'},{'real','finite','nonnegative','nonempty'});
assert(numel(amplitude)==numel(ridge) && numel(ridge)==numel(ridgeTime), ...
    '峰点频率、时间和幅度的长度必须相同。');
assert(numel(ridge)>=2 && all(diff(ridgeTime)>0), ...
    '需要至少两个不同时刻的峰点。');
if nargin<7
    pairs = wdr_sample_pairs(numel(ridge),M,cfg);
end
raw = wdr_estimate(x,time,ridgeTime,ridge,M,cfg,pairs);
bestScore = -Inf; bestA = NaN; bestB = NaN;
bestIteration = 0; outputFromLo = false;
triggerFlags = false(1,M); fitFlags = false(1,M); acceptedFlags = false(1,M);
loScores = nan(1,M); loA = nan(1,M); loB = nan(1,M);
inlierCount = zeros(1,M); positiveWeightCount = zeros(1,M);
bestScoreHistory = zeros(1,M);
triggerReferenceScores = nan(1,M);
acceptedBelowRawFlags = false(1,M);
halfTimeSquared = time.^2/2;

for m = 1:M
    if raw.candidateScores(m)>bestScore
        triggerFlags(m) = true;
        % 图1中J_best在局部优化分支结束之后更新；比较对象是旧历史值。
        previousBestScore = bestScore;
        triggerReferenceScores(m) = previousBestScore;
        selectedA = raw.candidateA(m); selectedB = raw.candidateB(m);
        selectedScore = raw.candidateScores(m);
        selectedFromLo = false;
        residual = abs(ridge-(selectedA*ridgeTime+selectedB));
        members = find(residual<=tau);
        inlierCount(m) = numel(members);
        if numel(members)>=2
            maxAmplitude = max(amplitude(members));
            if maxAmplitude>0
                % 式(9)：当前一致集内幅度归一化，乘上残差的双平方权重。
                u = residual(members)/tau;
                weights = (amplitude(members)/maxAmplitude).*(1-u.^2).^2;
                [aLo,bLo,fit] = wdr_weighted_line_fit( ...
                    ridgeTime(members),ridge(members),weights);
                positiveWeightCount(m) = fit.positivePointCount;
                if fit.applied
                    fitFlags(m) = true;
                    loA(m) = aLo; loB(m) = bLo;
                    % 与原候选一致，使用全部原始信号样本计算式(7)的J。
                    loScores(m) = abs(x.'*exp(-1j*(halfTimeSquared*aLo+time*bLo)));
                    % 旧版本在这里与本轮原候选J比较；那与论文图1不一致。
                    if loScores(m)>previousBestScore
                        selectedA = aLo; selectedB = bLo; selectedScore = loScores(m);
                        acceptedFlags(m) = true; selectedFromLo = true;
                        acceptedBelowRawFlags(m) = loScores(m)<raw.candidateScores(m);
                    end
                end
            end
        end
        % 无效或退化的重估保留本轮原候选；两分支都在此处更新历史模型。
        bestA = selectedA; bestB = selectedB; bestScore = selectedScore;
        bestIteration = m; outputFromLo = selectedFromLo;
    end
    bestScoreHistory(m) = bestScore;
end

% 保留原始候选历史，便于检查两方法是否使用了同一批随机候选。
estimate = raw;
estimate.a = bestA; estimate.b = bestB; estimate.score = bestScore;
estimate.omega = ridgeTime*bestA+bestB;
estimate.bestIteration = bestIteration;
estimate.bestPairs = pairs(:,bestIteration);
estimate.outputFromLo = outputFromLo;
estimate.rawBestScore = raw.score;
estimate.rawBestA = raw.a; estimate.rawBestB = raw.b;
estimate.rawBestIteration = raw.bestIteration;
estimate.triggerFlags = triggerFlags;
estimate.fitFlags = fitFlags;
estimate.acceptedFlags = acceptedFlags;
estimate.loCandidateScores = loScores;
estimate.loCandidateA = loA; estimate.loCandidateB = loB;
estimate.inlierCount = inlierCount;
estimate.positiveWeightCount = positiveWeightCount;
estimate.bestScoreHistory = bestScoreHistory;
estimate.triggerReferenceScores = triggerReferenceScores;
estimate.acceptedBelowRawFlags = acceptedBelowRawFlags;
estimate.loAcceptedBelowRawCount = nnz(acceptedBelowRawFlags);
estimate.decisionRule = '论文图1：重估J与进入本轮前的历史J比较';
estimate.loTriggerCount = nnz(triggerFlags);
estimate.loFitCount = nnz(fitFlags);
estimate.loAcceptedCount = nnz(acceptedFlags);
estimate.candidateCount = M;
estimate.additionalScoreCount = estimate.loFitCount;
estimate.totalScoreCount = M+estimate.additionalScoreCount;
estimate.tau = tau;
end
