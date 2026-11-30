function result = wdr_lo_compare(cfg)
% 师兄WD-LO-RANSAC与原WD-RANSAC的配对对照，只输出数值结构体。
% 按师兄式(4)(5)使用abs(WD)取峰，两方法共享相同峰点和全部M对样本。
% 按师兄式(1)使用复噪声总功率SNR；原信号模块通过3.0103dB换算复用。
% WD按表1的原始有限延迟集合计算，模型判决按图1的字面顺序。
validateattributes(cfg.trials,{'numeric'},{'scalar','integer','positive','<',25000});
validateattributes(cfg.mList,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.loTauBins,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(cfg.snrDb,{'numeric'},{'vector','real','finite','nonempty'});
validateattributes(cfg.seed,{'numeric'},{'scalar','integer','nonnegative','finite'});
nTrials = cfg.trials; nSnr = numel(cfg.snrDb); M = cfg.mList;
assert(cfg.seed+(nSnr-1)*100000+4*nTrials+1<=2^32-1, ...
    '试验种子超出随机数发生器允许的范围。');
result.cfg = cfg;
result.implementationVersion = '论文表1与图1字面流程_20261130';
result.methodNames = {'WD-RANSAC基线','师兄 WD-LO-RANSAC'};
result.snrDb = cfg.snrDb(:);
result.snrConvention = '信号功率/复噪声总功率';
result.peakConvention = '每个时刻取abs(WD)的最大峰，两方法相同';
result.componentSnrDb = result.snrDb+10*log10(2);
result.error = zeros(nTrials,nSnr,2);
result.totalSeconds = zeros(nTrials,nSnr,2);
result.methodSeconds = zeros(nTrials,nSnr,2);
result.estimatedA = zeros(nTrials,nSnr,2);
result.estimatedB = zeros(nTrials,nSnr,2);
result.score = zeros(nTrials,nSnr,2);
result.candidateCount = M*ones(nTrials,nSnr,2);
result.additionalScoreCount = zeros(nTrials,nSnr,2);
result.loTriggerCount = zeros(nTrials,nSnr);
result.loFitCount = zeros(nTrials,nSnr);
result.loAcceptedCount = zeros(nTrials,nSnr);
result.loAcceptedBelowRawCount = zeros(nTrials,nSnr);
result.rawRecordCount = zeros(nTrials,nSnr);
result.finalScoreGap = zeros(nTrials,nSnr);
result.outputFromLo = false(nTrials,nSnr);
result.wdSeconds = zeros(nTrials,nSnr);
result.peakSeconds = zeros(nTrials,nSnr);
result.samplingSeconds = zeros(nTrials,nSnr);
result.gridSetupSeconds = zeros(nTrials,nSnr);
result.trueA = zeros(nTrials,nSnr); result.trueB = zeros(nTrials,nSnr);
result.trialSeed = zeros(nTrials,nSnr); result.samplingSeed = zeros(nTrials,nSnr);
result.orderFirstMethod = zeros(nTrials,nSnr);
result.candidateMaxScoreDifference = zeros(nTrials,nSnr);
result.examples = cell(nSnr,1);
clockStart = tic;

for s = 1:nSnr
    for trial = 1:nTrials
        dataSeed = cfg.seed+(s-1)*100000+4*trial;
        samplingSeed = dataSeed+1;
        rng(dataSeed,'twister');
        % 原模块每个实分量方差为A^2*10^(-SNR/10)。加3.0103dB后，
        % 其两个实分量方差之和恰为本次论文SNR要求的复噪声总功率。
        signal = paper_signal(cfg,cfg.snrDb(s));

        timer = tic;
        [wd,omega,tWd] = wdr_lo_distribution(signal.x,cfg);
        result.wdSeconds(trial,s) = toc(timer);
        timer = tic;
        [ridge,amplitude] = wdr_ridge(abs(wd),omega);
        result.peakSeconds(trial,s) = toc(timer);
        timer = tic;
        deltaOmega = mean(diff(omega));
        assert(all(diff(omega)>0) && max(abs(diff(omega)-deltaOmega))<1e-9, ...
            '需要递增且等间隔的角频率网格。');
        methodCfg = cfg; methodCfg.loTau = cfg.loTauBins*deltaOmega;
        result.gridSetupSeconds(trial,s) = toc(timer);
        timer = tic;
        rng(samplingSeed,'twister');
        pairs = wdr_sample_pairs(numel(ridge),M,cfg);
        result.samplingSeconds(trial,s) = toc(timer);
        % 共用操作只实际计算一次，但其耗时完整计入两种算法各自的总时间。
        commonSeconds = result.wdSeconds(trial,s)+result.peakSeconds(trial,s)+ ...
            result.gridSetupSeconds(trial,s)+result.samplingSeconds(trial,s);
        order = circshift(1:2,[0 mod(s+trial,2)]);
        result.orderFirstMethod(trial,s) = order(1);
        for method = order
            timer = tic;
            if method==1
                baseline = wdr_estimate(signal.x,cfg.t,tWd,ridge,M,cfg,pairs);
                estimate = baseline;
            else
                improved = wdr_lo_estimate( ...
                    signal.x,cfg.t,tWd,ridge,amplitude,methodCfg,pairs);
                estimate = improved;
            end
            result.methodSeconds(trial,s,method) = toc(timer);
            result.totalSeconds(trial,s,method) = commonSeconds+result.methodSeconds(trial,s,method);
            % 真值仅用于计时外评价；保留全部失败试验，使用直接误差。
            result.error(trial,s,method) = mean((estimate.omega-signal.omegaTrue).^2);
            result.estimatedA(trial,s,method) = estimate.a;
            result.estimatedB(trial,s,method) = estimate.b;
            result.score(trial,s,method) = estimate.score;
        end
        % 一致性审计位于计时之外，不用于挑选输出或删去失败试验。
        scoreDifference = max(abs(baseline.candidateScores-improved.candidateScores));
        assert(scoreDifference<=1e-9*max(1,max(baseline.candidateScores)), ...
            '同一批原始候选的J计算不一致。');
        assert(improved.triggerFlags(1) && improved.candidateCount==M && ...
            improved.loFitCount<=improved.loTriggerCount && ...
            improved.totalScoreCount==M+improved.loFitCount, ...
            '局部优化触发或实际评分次数不正确。');
        previousScores = [-Inf improved.bestScoreHistory(1:end-1)];
        assert(all(diff(improved.bestScoreHistory)>=0) && ...
            isequal(improved.triggerFlags,baseline.candidateScores>previousScores), ...
            '触发必须比较进入本轮前的历史J，历史J不能下降。');
        assert(isequal(improved.acceptedFlags,improved.fitFlags & ...
            improved.loCandidateScores>improved.triggerReferenceScores), ...
            '必须按论文图1将重估J与进入本轮前的历史J比较。');
        result.candidateMaxScoreDifference(trial,s) = scoreDifference;
        result.loTriggerCount(trial,s) = improved.loTriggerCount;
        result.loFitCount(trial,s) = improved.loFitCount;
        result.loAcceptedCount(trial,s) = improved.loAcceptedCount;
        result.loAcceptedBelowRawCount(trial,s) = improved.loAcceptedBelowRawCount;
        previousRawScores = [-Inf cummax(baseline.candidateScores(1:end-1))];
        result.rawRecordCount(trial,s) = nnz(baseline.candidateScores>previousRawScores);
        result.finalScoreGap(trial,s) = improved.score-baseline.score;
        result.outputFromLo(trial,s) = improved.outputFromLo;
        result.additionalScoreCount(trial,s,2) = improved.additionalScoreCount;
        result.trueA(trial,s) = signal.a; result.trueB(trial,s) = signal.b;
        result.trialSeed(trial,s) = dataSeed;
        result.samplingSeed(trial,s) = samplingSeed;
        if trial==1
            result.examples{s} = struct('trial',trial,'ridgeTime',tWd,'ridge',ridge, ...
                'amplitude',amplitude,'pairs',pairs,'baseline',baseline,'improved',improved);
        end
        if cfg.showProgress && (mod(trial,100)==0 || trial==nTrials)
            fprintf('师兄算法对照：SNR %+g dB，%d/%d次，累计%.1f秒\n', ...
                cfg.snrDb(s),trial,nTrials,toc(clockStart));
        end
    end
end
result.omegaGrid = omega; result.ridgeTime = tWd;
result.deltaOmega = deltaOmega; result.tau = cfg.loTauBins*deltaOmega;
result.mse = reshape(mean(result.error,1),nSnr,2);
result.mseDb = 10*log10(result.mse);
result.meanTotalSeconds = reshape(mean(result.totalSeconds,1),nSnr,2);
result.meanLoTriggers = mean(result.loTriggerCount,1).';
result.meanLoFits = mean(result.loFitCount,1).';
result.meanRawRecordCount = mean(result.rawRecordCount,1).';
result.elapsedSeconds = toc(clockStart);
result.environment = struct('matlab',version,'computer',computer);
% 记录实际调用的文件路径，用于排查同名函数或旧路径造成的版本混用。
result.environment.functionFiles = struct( ...
    'wd',which('wdr_lo_distribution'),'lo',which('wdr_lo_estimate'), ...
    'baseline',which('wdr_estimate'),'weightedFit',which('wdr_weighted_line_fit'));
result.summary = table(result.snrDb,result.mseDb(:,1),result.mseDb(:,2), ...
    result.meanTotalSeconds(:,1),result.meanTotalSeconds(:,2), ...
    result.meanLoTriggers,result.meanLoFits,result.meanRawRecordCount, ...
    mean(result.loAcceptedBelowRawCount,1).',mean(result.finalScoreGap<0,1).', ...
    'VariableNames',{'SNR_dB','BaselineMSE_dB','LoMSE_dB', ...
    'BaselineSeconds','LoSeconds','MeanLoTriggers','MeanExtraJScores', ...
    'MeanRawRecordCount','MeanAcceptedBelowRaw','FinalJBelowBaselineFraction'});
result.notes = { ...
    '依据师兄稿件第2.3节式(8)-(10)：历史最优触发，一致点幅度与残差双权重，一次WLS。'; ...
    '每次重新计算权重，不累计权重；全部随机候选都从全局峰点产生，不做局部反馈抽样。'; ...
    '两方法共享全部M对点及相同WD峰点，原始候选均调用原wdr_estimate的分块评分。'; ...
    '师兄式(4)(5)使用abs(WD)取峰；旧run_demo和run_monte_carlo仍保留原signed取峰接口。'; ...
    '本入口SNR使用复噪声总功率定义，比旧模块实部或虚部分量方差定义低3.0103dB。'; ...
    '按图1字面顺序：先冻结旧历史J，再判断重估J是否高于旧历史J，最后更新模型；不额外比较重估J与本轮原始J。'; ...
    '图1允许接受J低于本轮原始候选的重估；这与正文当前生效模型都是最优模型的笼统表述存在歧义。'; ...
    '历史J仍逐轮不降，但不保证最终J大于原基线；不得再用跨方法J保护改变论文流程。'; ...
    'WLS采用时间中心化和缩放后的sqrt(w)线性求解，与稿件加权平方误差目标等价。'; ...
    '退化情况包括有效正权重点不足、时间秩不足和零幅度；均保留原候选，不额外重抽。'; ...
    '每个有效局部重估额外评价一次全信号J，不把额外J计算藏在M个随机候选之内。'; ...
    '真参数按4.1节分别矩形均匀抽取a、b，再拒绝不满足两端频率边界的组合；与旧端点均匀法分布等价但逐次样本不同。'; ...
    '稿件未明确两点抽样分布及高斯参数；当前沿用原WD-RANSAC的高斯抽样，此项仍待作者源码确认。'; ...
    'WD按式(3)和表1对-128到127直接求和，保留复数，取完整复数的abs；不替换端点或丢弃虚部。'; ...
    '表1频率边界解释为半开网格[-128*pi,128*pi)，间隔pi，正负端点不重复。'; ...
    '共享WD、取峰、网格设置和点对生成耗时分别计入两方法，LO方法另含扫描、权重、WLS及额外J。'; ...
    '直接角频率误差在时间与试验上线性平均后转dB，不作周期折回，不以真值筛选候选。'; ...
    '采样间隔按稿件表1解释为秒，角频率为rad/s，a为rad/s^2，b为t=0时的角频偏。'; ...
    '稿件使用10000次试验；按用户要求本入口仍为1000次，实际次数完整保存在cfg.trials中。'; ...
    '式(15)给出期望数量的上界，图6的8.4不能作为强制触发次数；同时保存原始候选纪录次数供检查。'; ...
    '没有作者源码；当前是在已说明歧义处按公式和图1实现，数值曲线一致性仍须实际验证。'};
end

function signal = paper_signal(cfg,snrDb)
% 按4.1节直接实现参数抽取方式，避免把分布等价误写成逐次样本相同。
while true
    a = (2*rand-1)*2*cfg.omegaLimit;
    b = (2*rand-1)*cfg.omegaLimit;
    if max(abs([b-a/2 b+a/2]))<=cfg.omegaLimit
        break;
    end
end
componentSnrDb = snrDb+10*log10(2);
signal = wdr_generate_lfm(cfg,componentSnrDb,[a b]);
signal.componentSnrDb = componentSnrDb;
signal.snrDb = snrDb;
end
