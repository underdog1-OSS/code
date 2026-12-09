function [estimate, detail] = wdr_oshea_finalize(x,time,ridgeTime,coarse,windowLength,knownCoarseJ)
% 只对已经选出的最终直线精化一次；用精化前后两个相干J决定是否接受。
% 峰点评分只负责选粗模型；此处不会对3000条候选恢复完整J评分。
% knownCoarseJ仅在粗模型原本由J评分时传入，以复用已经算出的相干分数。
x = x(:); time = time(:); ridgeTime = ridgeTime(:);
validateattributes(coarse.a,{'numeric'},{'scalar','real','finite'});
validateattributes(coarse.b,{'numeric'},{'scalar','real','finite'});
validateattributes(ridgeTime,{'numeric'},{'vector','real','finite','nonempty'});
assert(numel(x)==numel(time),'原始信号与时间轴长度不一致。');
if nargin<6 || isempty(knownCoarseJ)
    coarseJ = coherent_score(coarse.a,coarse.b);
    reusedCoarseJ = false;
else
    validateattributes(knownCoarseJ,{'numeric'},{'scalar','real','finite','nonnegative'});
    coarseJ = knownCoarseJ;
    reusedCoarseJ = true;
end
[aFine,bFine] = wdr_oshea_refine(x,time,coarse.a,coarse.b,windowLength);
valid = isfinite(aFine) && isfinite(bFine);
fineJ = NaN;
if valid
    fineJ = coherent_score(aFine,bFine);
    valid = isfinite(fineJ);
end
useFine = valid && fineJ>coarseJ;
estimate = coarse;
estimate.score = coarseJ;
if useFine
    estimate.a = aFine; estimate.b = bFine; estimate.score = fineJ;
end
estimate.omega = estimate.a*ridgeTime+estimate.b;
estimate.coarseSelectionScore = coarse.score;
estimate.scoreType = 'coherent_amplitude_J_after_final_refinement';
% bestIteration和bestPairs仍指向精化前的胜出候选，最终参数可能已不在原候选集中。
detail.attempted = true; detail.valid = valid; detail.usedRefinement = useFine;
detail.coarseJ = coarseJ; detail.fineJ = fineJ; detail.finalJ = estimate.score;
detail.fineA = aFine; detail.fineB = bFine;
detail.deltaA = aFine-coarse.a; detail.deltaB = bFine-coarse.b;
detail.reusedCoarseJ = reusedCoarseJ;
detail.windowLength = windowLength;
detail.refinementCount = 1;

    function value = coherent_score(a,b)
        phase = 0.5*a*time.^2+b*time;
        value = abs(sum(x.*exp(-1j*phase)));
    end
end
