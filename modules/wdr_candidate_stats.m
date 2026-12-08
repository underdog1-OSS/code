function stats = wdr_candidate_stats(scores,gapDb)
% 统计相对本次最高J的高评分候选，不使用真值、不改变模型选择。
% J为幅度，功率差gapDb对应幅度比10^(-gapDb/20)。包含边界和同分。
% 不固定取前若干条/百分比，否则候选数量会被人为固定。
% 按生成的候选计数，重复点对或相同直线不去重。
validateattributes(scores,{'numeric'},{'real','finite','vector','nonempty','nonnegative'});
validateattributes(gapDb,{'numeric'},{'real','finite','scalar','nonnegative'});
scores = scores(:);
stats.gapDb = gapDb;
stats.amplitudeRatio = 10^(-gapDb/20);
stats.totalCount = numel(scores);
stats.maxScore = max(scores);
stats.threshold = stats.maxScore*stats.amplitudeRatio;
if stats.maxScore==0
    % 所有J均为零时没有正相干证据，不将全部零分线视作高分候选。
    stats.highScoreCount = 0;
else
    stats.highScoreCount = nnz(scores>=stats.threshold);
end
stats.highScoreFraction = stats.highScoreCount/stats.totalCount;
end
