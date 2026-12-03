function result = wdr_sp_compare(cfg)
% 配对Monte Carlo：同信号/同点对、交替计时顺序、保存可重放的诊断数据。
assert(isscalar(cfg.mList),'只支持单个候选预算M。');
validateattributes(cfg.trials,{'numeric'},{'scalar','integer','positive'});
validateattributes(cfg.sp.keepCount,{'numeric'},{'scalar','integer','positive'});
assert(exist('awgn','file')~=0,'需要Communications Toolbox中的awgn函数。');
if isempty(cfg.resultFile)
    stamp = char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
    cfg.resultFile = fullfile(cfg.outputDir,sprintf('wdr_sp_M%d_L%d_%s.mat', ...
        cfg.mList,cfg.sp.keepCount,stamp));
end
if cfg.saveResults && isfile(cfg.resultFile)
    error('结果文件已存在，请更换cfg.resultFile以避免覆盖已有实验。');
end
if cfg.warmup
    saved = rng;
    warmSignal = wdr_generate_lfm(cfg,0,[0 0]); warmState = rng;
    wdr_sp_run_method(warmSignal,cfg,1);
    rng(warmState); wdr_sp_run_method(warmSignal,cfg,2);
    rng(saved);
end
rng(cfg.seed);
nSnr = numel(cfg.snrDb); n = cfg.trials;
result.cfg = cfg; result.initialRngState = rng;
result.methodNames = {'WD-RANSAC','空间预筛 WD-RANSAC'};
result.snrDb = cfg.snrDb(:); result.status = 'running';
result.completedTrials = zeros(nSnr,1); result.completedSnr = 0;
result.ifError = nan(n,nSnr,2); result.totalSeconds = nan(n,nSnr,2);
result.estimatedA = nan(n,nSnr,2); result.estimatedB = nan(n,nSnr,2);
result.bestScore = nan(n,nSnr,2);
result.bestCandidateIndex = zeros(n,nSnr,2,'uint32');
result.trueA = nan(n,nSnr); result.trueB = nan(n,nSnr);
for field = {'wdSeconds','ridgeSeconds','estimatorSeconds'}
    result.timing.(field{1}) = nan(n,nSnr,2);
end
for field = {'gridSeconds','supportSeconds','selectionSeconds','coherentSeconds'}
    result.timing.(field{1}) = nan(n,nSnr);
end
result.diagnostics.retainedCount = zeros(n,nSnr,'uint32');
result.diagnostics.supportCutoff = zeros(n,nSnr,'uint16');
result.diagnostics.baselineWinnerRetained = false(n,nSnr);
result.diagnostics.baselineWinnerSupport = zeros(n,nSnr,'uint16');
result.diagnostics.improvedWinnerSupport = zeros(n,nSnr,'uint16');
result.diagnostics.testedResidualFraction = nan(n,nSnr);
result.diagnostics.scoreLoss = nan(n,nSnr);
result.diagnostics.executionOrder = zeros(n,nSnr,2,'uint8');
result.trialRngState = cell(n,nSnr);
result.details.firstTrials = cell(min(cfg.sp.detailTrialsPerSnr,n),nSnr);
result.details.worstScoreLoss = cell(nSnr,1);
result.details.worstMseIncrease = cell(nSnr,1);
result.environment = struct('matlab',version,'computer',computer,'communications',ver('comm'));
% 把实际执行源文件随数据保存，后续代码变更后仍能核对当时实现。
sourceNames = {'wdr_config','wdr_generate_lfm','wdr_distribution','wdr_ridge', ...
    'wdr_sample_pairs','wdr_estimate','wdr_sp_config','wdr_sp_grid', ...
    'wdr_sp_support','wdr_sp_select','wdr_sp_estimate','wdr_sp_run_method', ...
    'wdr_sp_compare','wdr_sp_plot','wdr_sp_replay','wdr_sp_save'};
for k = 1:numel(sourceNames)
    result.sourceFiles(k).name = [sourceNames{k} '.m'];
    result.sourceFiles(k).text = fileread(which(sourceNames{k}));
end
wallTimer = tic;
try
    for s = 1:nSnr
        worstLoss = -Inf; worstIncrease = -Inf;
        for trial = 1:n
            result.trialRngState{trial,s} = rng;
            signal = wdr_generate_lfm(cfg,cfg.snrDb(s));
            estimationState = rng;
            if mod(trial+s,2)==0, order = [1 2]; else, order = [2 1]; end
            runs = cell(1,2); states = cell(1,2);
            for method = order
                rng(estimationState);    % RNG恢复在计时之外；两者独立生成同一批点对。
                runs{method} = wdr_sp_run_method(signal,cfg,method);
                states{method} = rng;
            end
            assert(isequal(states{1},states{2}) && ...
                isequal(runs{1}.estimate.candidatePairs,runs{2}.estimate.candidatePairs), ...
                '两种方法的候选点对或随机数消耗不一致。');
            rng(states{1});              % 继续原始基线的连续随机流。
            baseline = runs{1}.estimate; improved = runs{2}.estimate;
            result.trueA(trial,s) = signal.a; result.trueB(trial,s) = signal.b;
            for method = 1:2
                e = runs{method}.estimate;
                omegaHat = e.a*cfg.tWd+e.b;
                result.ifError(trial,s,method) = mean((omegaHat-signal.omegaTrue).^2);
                result.totalSeconds(trial,s,method) = runs{method}.totalSeconds;
                result.estimatedA(trial,s,method) = e.a;
                result.estimatedB(trial,s,method) = e.b;
                result.bestScore(trial,s,method) = e.score;
                result.bestCandidateIndex(trial,s,method) = uint32(e.bestIteration);
                for field = {'wdSeconds','ridgeSeconds','estimatorSeconds'}
                    result.timing.(field{1})(trial,s,method) = runs{method}.stage.(field{1});
                end
            end
            for field = {'gridSeconds','supportSeconds','selectionSeconds','coherentSeconds'}
                result.timing.(field{1})(trial,s) = improved.stage.(field{1});
            end
            retained = ismember(baseline.bestIteration,improved.selectedCandidateIndices);
            loss = max(0,baseline.score-improved.score);
            result.diagnostics.retainedCount(trial,s) = uint32(improved.retainedCount);
            result.diagnostics.supportCutoff(trial,s) = uint16(improved.supportCutoff);
            result.diagnostics.baselineWinnerRetained(trial,s) = retained;
            result.diagnostics.baselineWinnerSupport(trial,s) = ...
                uint16(improved.supportCounts(baseline.bestIteration));
            result.diagnostics.improvedWinnerSupport(trial,s) = ...
                uint16(improved.supportCounts(improved.bestIteration));
            result.diagnostics.testedResidualFraction(trial,s) = improved.spatial.testedFraction;
            result.diagnostics.scoreLoss(trial,s) = loss;
            result.diagnostics.executionOrder(trial,s,:) = reshape(uint8(order),1,1,2);
            increase = result.ifError(trial,s,2)-result.ifError(trial,s,1);
            if trial<=cfg.sp.detailTrialsPerSnr || loss>worstLoss || increase>worstIncrease
                record = diagnostic_record(signal,runs,trial,s,cfg);
                if trial<=cfg.sp.detailTrialsPerSnr
                    result.details.firstTrials{trial,s} = record;
                end
                if loss>worstLoss
                    worstLoss = loss; result.details.worstScoreLoss{s} = record;
                end
                if increase>worstIncrease
                    worstIncrease = increase; result.details.worstMseIncrease{s} = record;
                end
            end
            result.completedTrials(s) = trial;
            % 长实验中每50次报告一次，除了最后两张图不创建任何诊断图。
            if cfg.showProgress && (trial==1 || mod(trial,50)==0 || trial==n)
                fprintf('SNR=%5.1f dB：%d/%d；本次保留%d/%d条候选。\n', ...
                    cfg.snrDb(s),trial,n,improved.retainedCount,cfg.mList);
            end
        end
        result.completedSnr = s;
        result = summarize(result);
        result.finalRngState = rng;
        result.elapsedSeconds = toc(wallTimer);
        wdr_sp_save(result);
        if cfg.showProgress
            fprintf('  MSE基线/改进=%.3f/%.3f dB；耗时=%.5f/%.5f s；赢家保留率=%.1f%%。\n', ...
                result.mseDb(s,1),result.mseDb(s,2), ...
                result.meanTotalSeconds(s,1),result.meanTotalSeconds(s,2), ...
                100*result.winnerRetentionRate(s));
        end
    end
    result.status = 'complete'; result.finalRngState = rng;
    result.elapsedSeconds = toc(wallTimer);
    wdr_sp_save(result);
catch exception
    result.status = 'failed'; result.finalRngState = rng;
    result.elapsedSeconds = toc(wallTimer);
    result.failure = struct('identifier',exception.identifier, ...
        'message',exception.message,'report',getReport(exception,'extended','hyperlinks','off'));
    wdr_sp_save(result);
    rethrow(exception);
end
end

function result = summarize(result)
nSnr = numel(result.snrDb);
result.mse = reshape(mean(result.ifError,1,'omitnan'),nSnr,2);
result.mseDb = 10*log10(result.mse);
result.meanTotalSeconds = reshape(mean(result.totalSeconds,1,'omitnan'),nSnr,2);
result.meanRetainedCount = nan(nSnr,1); result.winnerRetentionRate = nan(nSnr,1);
result.meanTestedResidualFraction = nan(nSnr,1);
for s = 1:nSnr
    n = result.completedTrials(s);
    if n==0, continue; end
    result.meanRetainedCount(s) = mean(double(result.diagnostics.retainedCount(1:n,s)));
    result.winnerRetentionRate(s) = mean(result.diagnostics.baselineWinnerRetained(1:n,s));
    result.meanTestedResidualFraction(s) = mean(result.diagnostics.testedResidualFraction(1:n,s));
end
result.speedup = result.meanTotalSeconds(:,1)./result.meanTotalSeconds(:,2);
end

function record = diagnostic_record(signal,runs,trial,s,cfg)
base = runs{1}.estimate; improved = runs{2}.estimate;
record.trial = trial; record.snrIndex = s; record.snrDb = cfg.snrDb(s);
record.trueParameters = [signal.a signal.b]; record.x = signal.x;
record.ridge = runs{1}.ridge; record.ridgeIndex = uint16(runs{1}.ridgeIndex);
record.ridgeAmplitude = runs{1}.ridgeAmplitude;
record.candidatePairs = uint16(base.candidatePairs);
record.candidateA = base.candidateA; record.candidateB = base.candidateB;
record.baselineScores = base.candidateScores;
record.supportCounts = uint16(improved.supportCounts);
record.selectedCandidateIndices = uint32(improved.selectedCandidateIndices);
record.supportCutoff = improved.supportCutoff;
record.bestCandidateIndices = [base.bestIteration improved.bestIteration];
record.bestScores = [base.score improved.score];
record.totalSeconds = [runs{1}.totalSeconds runs{2}.totalSeconds];
record.spatial = improved.spatial;
end
