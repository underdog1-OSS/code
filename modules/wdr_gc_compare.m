function result = wdr_gc_compare(cfg)
% 原WD-RANSAC与“搜索结束后单次图割重估”的配对Monte Carlo对照。
% 两方法共享相同噪声信号、signed WD峰点、M个随机点对和原始评分。
% SNR沿用Djurovic 2016及旧run_monte_carlo：A^2/每个实噪声分量方差。
% 总时间=WD+取峰+频率网格设置+点对生成+各方法完整估计时间。
% 真值仅在计时外用于最终IF MSE；全部试验均保留，不筛除失败样本。
validateattributes(cfg.trials,{'numeric'}, ...
    {'scalar','integer','positive','finite','<',25000});
validateattributes(cfg.mList,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.gcTauBins,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(cfg.gcBeta,{'numeric'},{'scalar','real','nonnegative','finite'});
validateattributes(cfg.snrDb,{'numeric'},{'vector','real','finite','nonempty'});
validateattributes(cfg.seed,{'numeric'},{'scalar','integer','nonnegative','finite'});
nTrials = cfg.trials; nSnr = numel(cfg.snrDb); M = cfg.mList;
assert(cfg.seed+(nSnr-1)*100000+4*nTrials+1<=2^32-1, ...
    'wdr:GcSeedRange','试验种子超出随机数发生器允许的范围。');
result.cfg = cfg;
result.methodNames = {'WD-RANSAC','WD-RANSAC + 单次图割重估'};
result.snrDb = cfg.snrDb(:);
result.snrConvention = '原WD论文口径：A^2/实部或虚部各分量噪声方差';
result.peakConvention = '每个时刻取signed WD最大峰，两方法相同';
result.error = zeros(nTrials,nSnr,2);
result.totalSeconds = zeros(nTrials,nSnr,2);
result.methodSeconds = zeros(nTrials,nSnr,2);
result.estimatedA = zeros(nTrials,nSnr,2);
result.estimatedB = zeros(nTrials,nSnr,2);
result.score = zeros(nTrials,nSnr,2);
result.wdSeconds = zeros(nTrials,nSnr);
result.peakSeconds = zeros(nTrials,nSnr);
result.gridSetupSeconds = zeros(nTrials,nSnr);
result.samplingSeconds = zeros(nTrials,nSnr);
result.additionalScoreCount = zeros(nTrials,nSnr,2);
result.gcSelectedCount = zeros(nTrials,nSnr);
result.gcEdgeCount = zeros(nTrials,nSnr);
result.gcFitCount = zeros(nTrials,nSnr);
result.gcAcceptedCount = zeros(nTrials,nSnr);
result.candidateMaxScoreDifference = zeros(nTrials,nSnr);
result.orderFirstMethod = zeros(nTrials,nSnr);
result.trialSeed = zeros(nTrials,nSnr);
result.samplingSeed = zeros(nTrials,nSnr);
result.trueA = zeros(nTrials,nSnr); result.trueB = zeros(nTrials,nSnr);
result.examples = cell(nSnr,1);
clockStart = tic;

for s = 1:nSnr
    for trial = 1:nTrials
        dataSeed = cfg.seed+(s-1)*100000+4*trial;
        samplingSeed = dataSeed+1;
        rng(dataSeed,'twister');
        signal = wdr_generate_lfm(cfg,cfg.snrDb(s));

        timer = tic;
        [wd,omega,tWd] = wdr_distribution(signal.x,cfg);
        result.wdSeconds(trial,s) = toc(timer);
        timer = tic;
        ridge = wdr_ridge(wd,omega);
        result.peakSeconds(trial,s) = toc(timer);
        timer = tic;
        deltaOmega = mean(diff(omega));
        assert(all(diff(omega)>0) && max(abs(diff(omega)-deltaOmega))<1e-9, ...
            'wdr:GcFrequencyGrid','需要递增且等间隔的角频率网格。');
        methodCfg = cfg;
        methodCfg.gcTau = cfg.gcTauBins*deltaOmega;
        result.gridSetupSeconds(trial,s) = toc(timer);
        timer = tic;
        rng(samplingSeed,'twister');
        pairs = wdr_sample_pairs(numel(ridge),M,cfg);
        result.samplingSeconds(trial,s) = toc(timer);
        % 共用操作计算一次，但完整计入两种算法各自的总时间。
        commonSeconds = result.wdSeconds(trial,s)+result.peakSeconds(trial,s)+ ...
            result.gridSetupSeconds(trial,s)+result.samplingSeconds(trial,s);
        % 交替执行次序，减小缓存及固定先后顺序对耗时比较的影响。
        order = circshift(1:2,[0 mod(s+trial,2)]);
        result.orderFirstMethod(trial,s) = order(1);
        for method = order
            timer = tic;
            if method==1
                baseline = wdr_estimate(signal.x,cfg.t,tWd,ridge,M,cfg,pairs);
                estimate = baseline;
            else
                improved = wdr_gc_estimate( ...
                    signal.x,cfg.t,tWd,ridge,methodCfg,pairs);
                estimate = improved;
            end
            result.methodSeconds(trial,s,method) = toc(timer);
            result.totalSeconds(trial,s,method) = commonSeconds+ ...
                result.methodSeconds(trial,s,method);
            % 先对时间点的平方误差平均，再对全部试验平均，最后转dB。
            result.error(trial,s,method) = mean((estimate.omega-signal.omegaTrue).^2);
            result.estimatedA(trial,s,method) = estimate.a;
            result.estimatedB(trial,s,method) = estimate.b;
            result.score(trial,s,method) = estimate.score;
        end

        % 配对一致性审计在计时外；不用真值选择参数或决定接受哪条轨迹。
        scoreDifference = max(abs(baseline.candidateScores-improved.candidateScores));
        scoreTolerance = 1e-9*max(1,max(baseline.candidateScores));
        assert(scoreDifference<=scoreTolerance && ...
            isequal(baseline.bestPairs,improved.bestPairs), ...
            'wdr:GcCandidateMismatch','两方法必须使用相同原始候选与起始最好轨迹。');
        assert(improved.score+scoreTolerance>=baseline.score && ...
            improved.gcGraphCount==1 && improved.gcFitCount<=1 && ...
            improved.additionalScoreCount==improved.gcFitCount && ...
            improved.totalScoreCount==M+improved.additionalScoreCount && ...
            improved.gcAcceptedCount<=improved.gcFitCount, ...
            'wdr:GcProtocol','单次局部处理、额外评分次数或相干得分回退规则不正确。');
        result.candidateMaxScoreDifference(trial,s) = scoreDifference;
        result.additionalScoreCount(trial,s,2) = improved.additionalScoreCount;
        result.gcSelectedCount(trial,s) = improved.gcSelectedCount;
        result.gcEdgeCount(trial,s) = improved.gcGraph.edgeCount;
        result.gcFitCount(trial,s) = improved.gcFitCount;
        result.gcAcceptedCount(trial,s) = improved.gcAcceptedCount;
        result.trialSeed(trial,s) = dataSeed;
        result.samplingSeed(trial,s) = samplingSeed;
        result.trueA(trial,s) = signal.a; result.trueB(trial,s) = signal.b;
        if trial==1
            result.examples{s} = struct('ridgeTime',tWd,'ridge',ridge, ...
                'baselineA',baseline.a,'baselineB',baseline.b, ...
                'baselineScore',baseline.score,'improvedA',improved.a, ...
                'improvedB',improved.b,'improvedScore',improved.score, ...
                'gcInlierMask',improved.gcInlierMask,'gcGraph',improved.gcGraph, ...
                'gcWeights',improved.gcWeights,'outputFromGc',improved.outputFromGc);
        end
        if cfg.showProgress && (mod(trial,100)==0 || trial==nTrials)
            fprintf('单次图割对照：SNR %+g dB，%d/%d次，累计%.1f秒\n', ...
                cfg.snrDb(s),trial,nTrials,toc(clockStart));
        end
    end
end

result.omegaGrid = omega; result.ridgeTime = tWd;
result.deltaOmega = deltaOmega; result.tau = cfg.gcTauBins*deltaOmega;
result.mse = reshape(mean(result.error,1),nSnr,2);
result.mseDb = 10*log10(result.mse);
result.meanTotalSeconds = reshape(mean(result.totalSeconds,1),nSnr,2);
result.meanAdditionalScoreCount = reshape(mean(result.additionalScoreCount,1),nSnr,2);
result.gcAcceptedFraction = mean(result.gcAcceptedCount,1).';
result.meanGcSelectedCount = mean(result.gcSelectedCount,1).';
result.meanGcEdgeCount = mean(result.gcEdgeCount,1).';
result.elapsedSeconds = toc(clockStart);
result.environment = struct('matlab',version,'computer',computer);
result.summary = table(result.snrDb,result.mseDb(:,1),result.mseDb(:,2), ...
    1000*result.meanTotalSeconds(:,1),1000*result.meanTotalSeconds(:,2), ...
    result.gcAcceptedFraction,result.meanGcSelectedCount, ...
    'VariableNames',{'SNR_dB','BaselineMSE_dB','GcMSE_dB', ...
    'BaselineTime_ms','GcTime_ms','GcAcceptedFraction','MeanGcSelectedPoints'});
result.notes = { ...
    '原WD-RANSAC的全部M个候选完成后，仅对最终最好轨迹进行一次局部处理。'; ...
    '两方法共用signed WD逐时刻最大峰及同一批高斯随机点对，保留全部试验。'; ...
    'SNR沿用原WD论文的实部/虚部分量方差口径，与师兄LO入口的总复噪声口径不同。'; ...
    '图只考虑相邻时刻：有符号残差之差不超过2*tau才连边，候选斜率已被扣除。'; ...
    '代价为min((r/tau)^2,4)与外点常数1，成对项借鉴期刊版式(6)，beta直接乘成对项。'; ...
    '二状态递推精确求此链图能量的最小标签，并回溯；不枚举全部标签、不搜索整张WD。'; ...
    '图割选中且r<2*tau的点使用(1-(r/(2*tau))^2)^2权重，一次WLS替代内层RANSAC。'; ...
    '至少三个有效时刻、拟合不退化才评价一次额外J；只有严格更高J才接受。'; ...
    '总时间包含WD、取峰、网格设置、点对生成、M次原评分及新增图割/WLS/J处理。'; ...
    '误差与一致性审计不计入算法时间；直接角频率MSE先线性平均再转dB。'; ...
    '这是简化迁移方案，beta=0.25及tau=3个频率格为初始设计，收益需实际仿真验证。'};
end
