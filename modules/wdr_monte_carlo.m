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
