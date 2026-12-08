function result = wdr_monte_carlo(cfg)
% 实验模块：按SNR顺序使用连续随机流，统计最终IF误差和单次估计耗时。
% 只在实验开始时设置一次rng，不在循环内重新设置种子。
validateattributes(cfg.trials,{'numeric'},{'scalar','integer','positive'});
validateattributes(cfg.mList,{'numeric'},{'vector','integer','positive','nonempty'});
rng(cfg.seed);
nSnr = numel(cfg.snrDb); nM = numel(cfg.mList);
result.cfg = cfg; result.initialRngState = rng;
result.snrDb = cfg.snrDb(:);
result.wdError = zeros(cfg.trials,nSnr);
result.ransacError = zeros(cfg.trials,nSnr,nM);
result.trueA = zeros(cfg.trials,nSnr); result.trueB = zeros(cfg.trials,nSnr);
result.estimatedA = zeros(cfg.trials,nSnr,nM); result.estimatedB = result.estimatedA;
result.wdMse = zeros(nSnr,1); result.ransacMse = zeros(nSnr,nM);
result.totalSeconds = zeros(cfg.trials,nSnr);
result.snrSeconds = zeros(nSnr,1); result.rngStateAtSnr = cell(nSnr,1);
% 以下仅保存已有J的诊断统计；不增加评分、不消耗随机数、不影响选线。
result.candidateStats.gapDb = cfg.candidateScoreGapDb;
result.candidateStats.amplitudeRatio = 10^(-cfg.candidateScoreGapDb/20);
result.candidateStats.definition = ...
    '按候选计数，包含重复直线；相对高分不等于接近真值；全零评分计0。';
for field = {'highScoreCount','highScoreFraction','maxScore','threshold'}
    result.candidateStats.(field{1}) = zeros(cfg.trials,nSnr,nM);
end
totalTimer = tic;
for s = 1:nSnr
    snrTimer = tic;
    result.rngStateAtSnr{s} = rng;
    wdErrorThisSnr = zeros(1,cfg.trials);
    ransacErrorThisSnr = zeros(nM,cfg.trials);
    for trial = 1:cfg.trials
        signal = wdr_generate_lfm(cfg,cfg.snrDb(s));
        % 完整单次估计计时包含WD、取峰、抽样、两点建模和全部相干评分。
        % 信号生成、真值误差统计、回归检查、绘图和保存均不计入。
        estimationTimer = tic;
        [wd,omega,tWd] = wdr_distribution(signal.x,cfg);
        ridge = wdr_ridge(wd,omega);
        estimate = wdr_estimate(signal.x,cfg.t,tWd,ridge,cfg.mList,cfg);
        result.totalSeconds(trial,s) = toc(estimationTimer);
        % 完整估计计时已经结束；只统计原估计器返回的候选评分。
        for k = 1:nM
            candidate = wdr_candidate_stats( ...
                estimate.candidateScores(1:cfg.mList(k)),cfg.candidateScoreGapDb);
            result.candidateStats.highScoreCount(trial,s,k) = candidate.highScoreCount;
            result.candidateStats.highScoreFraction(trial,s,k) = candidate.highScoreFraction;
            result.candidateStats.maxScore(trial,s,k) = candidate.maxScore;
            result.candidateStats.threshold(trial,s,k) = candidate.threshold;
        end
        wdErrorThisSnr(trial) = mean((ridge-signal.omegaTrue).^2);
        for k = 1:nM
            % 按原程序的行向量运算顺序计算，保持直接频率误差而不作周期折回。
            omegaHat = estimate.a(k)*cfg.tWd+estimate.b(k);
            ransacErrorThisSnr(k,trial) = mean((omegaHat-signal.omegaTrue).^2);
        end
        result.wdError(trial,s) = wdErrorThisSnr(trial);
        result.ransacError(trial,s,:) = reshape(ransacErrorThisSnr(:,trial),1,1,nM);
        result.trueA(trial,s) = signal.a; result.trueB(trial,s) = signal.b;
        result.estimatedA(trial,s,:) = reshape(estimate.a,1,1,nM);
        result.estimatedB(trial,s,:) = reshape(estimate.b,1,1,nM);
    end
    result.wdMse(s) = mean(wdErrorThisSnr);
    for k = 1:nM
        result.ransacMse(s,k) = mean(ransacErrorThisSnr(k,:));
    end
    result.snrSeconds(s) = toc(snrTimer);
    if cfg.showProgress
        fprintf('SNR=%5.1f dB 完成，%d次，用时%.2f秒。\n', ...
            cfg.snrDb(s),cfg.trials,result.snrSeconds(s));
    end
end
result.wdMseDb = 10*log10(result.wdMse);
result.ransacMseDb = 10*log10(result.ransacMse);
result.meanTotalSeconds = mean(result.totalSeconds,1).';
result.candidateStats.meanHighScoreCount = reshape( ...
    mean(result.candidateStats.highScoreCount,1),nSnr,nM);
result.candidateStats.medianHighScoreCount = reshape( ...
    median(result.candidateStats.highScoreCount,1),nSnr,nM);
result.candidateStats.meanHighScoreFraction = reshape( ...
    mean(result.candidateStats.highScoreFraction,1),nSnr,nM);
% 兼容不同矩阵方向的读取方式：WD为行向量，RANSAC为M×SNR矩阵。
result.IF_MSE_WD = result.wdMse.';
result.IF_MSE_RANSAC = result.ransacMse.';
result.finalRngState = rng;
result.elapsedSeconds = toc(totalTimer);
result.environment = struct('matlab',version,'computer',computer, ...
    'configFile',which('wdr_config'),'estimateFile',which('wdr_estimate'));
if cfg.showProgress
    fprintf('全部完成：%.2f秒，约%.2f分钟。\n',result.elapsedSeconds,result.elapsedSeconds/60);
end
end
