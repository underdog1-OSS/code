function result = wdr_dpcp_compare(cfg)
% 同信号、同候选点对的配对Monte Carlo；交替运行顺序以减少计时偏差。
validateattributes(cfg.mList,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.trials,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.snrDb,{'numeric'},{'real','vector','nonempty','finite'});
assert(exist('awgn','file')~=0,'需要Communications Toolbox中的awgn函数。');
if cfg.saveResults
    if ~isfolder(cfg.matDir)
        [created,message] = mkdir(cfg.matDir);
        assert(created,'无法创建MAT数据目录：%s',message);
    end
    if isempty(cfg.resultFile)
        stamp = char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
        cfg.resultFile = fullfile(cfg.matDir,sprintf('wdr_dpcp_M%d_%s.mat',cfg.mList,stamp));
    end
    assert(isfolder(fileparts(cfg.resultFile)) && ~isfile(cfg.resultFile), ...
        '结果文件父目录不存在或文件已存在；请使用新的文件名。');
end
if cfg.warmup, warmup_methods(cfg); end
rng(cfg.seed);
n = cfg.trials; nSnr = numel(cfg.snrDb);
result.cfg = cfg; result.initialRngState = rng;
result.methodNames = {'WD-RANSAC','WD-DPCP-LO-RANSAC'};
result.snrDb = cfg.snrDb(:); result.status = 'running';
result.completedTrials = zeros(nSnr,1); result.completedSnr = 0;
result.ifError = nan(n,nSnr,2); result.totalSeconds = nan(n,nSnr,2);
result.estimatedA = nan(n,nSnr,2); result.estimatedB = nan(n,nSnr,2);
result.bestScore = nan(n,nSnr,2); result.bestWasRefined = false(n,nSnr);
result.trueA = nan(n,nSnr); result.trueB = nan(n,nSnr);
result.rngStateAtSnr = cell(nSnr,1);
for field = {'wdSeconds','ridgeSeconds','estimatorSeconds'}
    result.timing.(field{1}) = nan(n,nSnr,2);
end
for field = {'localAttempts','innerIterations','backtrackEvaluations', ...
        'extraScoreEvaluations','acceptedRefinements','totalInliers'}
    result.diagnostics.(field{1}) = zeros(n,nSnr);
end
result.diagnostics.executionOrder = zeros(n,nSnr,2,'uint8');
result.environment = struct('matlab',version,'computer',computer,'communications',ver('comm'));
sourceNames = {'wdr_config','wdr_distribution','wdr_ridge','wdr_generate_lfm', ...
    'wdr_sample_pairs','wdr_estimate','wdr_dpcp_config','wdr_dpcp_prepare', ...
    'wdr_dpcp_refine','wdr_dpcp_estimate','wdr_dpcp_run_method', ...
    'wdr_dpcp_compare','wdr_dpcp_save','wdr_dpcp_plot'};
result.sourceFiles = repmat(struct('name','','text',''),1,numel(sourceNames));
for k = 1:numel(sourceNames)
    result.sourceFiles(k).name = [sourceNames{k} '.m'];
    result.sourceFiles(k).text = fileread(which(sourceNames{k}));
end
wallTimer = tic;
try
    for s = 1:nSnr
        result.rngStateAtSnr{s} = rng;
        for trial = 1:n
            signal = wdr_generate_lfm(cfg,cfg.snrDb(s));
            estimationState = rng;
            if mod(trial+s,2)==0, order = [1 2]; else, order = [2 1]; end
            runs = cell(1,2); states = cell(1,2);
            for method = order
                rng(estimationState);
                runs{method} = wdr_dpcp_run_method(signal,cfg,method);
                states{method} = rng;
            end
            assert(isequal(states{1},states{2}) && ...
                isequal(runs{1}.estimate.candidatePairs,runs{2}.estimate.candidatePairs), ...
                '两种方法改变了候选点对或随机数消耗顺序。');
            rng(states{1}); % 延续原基线的随机流，不重复消耗第二套随机数。
            result.trueA(trial,s) = signal.a; result.trueB(trial,s) = signal.b;
            for method = 1:2
                e = runs{method}.estimate;
                omegaHat = e.a*cfg.tWd+e.b;
                result.ifError(trial,s,method) = mean((omegaHat-signal.omegaTrue).^2);
                result.totalSeconds(trial,s,method) = runs{method}.totalSeconds;
                result.estimatedA(trial,s,method) = e.a;
                result.estimatedB(trial,s,method) = e.b;
                result.bestScore(trial,s,method) = e.score;
                for field = {'wdSeconds','ridgeSeconds','estimatorSeconds'}
                    result.timing.(field{1})(trial,s,method) = runs{method}.stage.(field{1});
                end
            end
            improved = runs{2}.estimate;
            assert(improved.score>=runs{1}.estimate.score,'局部优化丢弃了更高J的原候选。');
            result.bestWasRefined(trial,s) = improved.bestWasRefined;
            fields = fieldnames(improved.dpcp);
            for k = 1:numel(fields)
                result.diagnostics.(fields{k})(trial,s) = improved.dpcp.(fields{k});
            end
            result.diagnostics.executionOrder(trial,s,:) = reshape(uint8(order),1,1,2);
            result.completedTrials(s) = trial;
            if cfg.showProgress && (trial==1 || mod(trial,50)==0 || trial==n)
                fprintf('SNR=%5.1f dB：%d/%d；LO尝试%d次，额外J %d次。\n', ...
                    cfg.snrDb(s),trial,n,improved.dpcp.localAttempts, ...
                    improved.dpcp.extraScoreEvaluations);
            end
        end
        result.completedSnr = s; result = summarize_result(result);
        result.finalRngState = rng; result.elapsedSeconds = toc(wallTimer);
        wdr_dpcp_save(result);
        if cfg.showProgress
            fprintf('  最终MSE=%.3f/%.3f dB；完整耗时=%.3f/%.3f ms。\n', ...
                result.mseDb(s,1),result.mseDb(s,2), ...
                1e3*result.meanTotalSeconds(s,1),1e3*result.meanTotalSeconds(s,2));
        end
    end
    result.status = 'complete'; result.finalRngState = rng;
    result.elapsedSeconds = toc(wallTimer); wdr_dpcp_save(result);
catch exception
    result.status = 'failed'; result = summarize_result(result);
    result.finalRngState = rng; result.elapsedSeconds = toc(wallTimer);
    result.failure = struct('identifier',exception.identifier,'message',exception.message);
    wdr_dpcp_save(result);
    rethrow(exception);
end
end

function warmup_methods(cfg)
saved = rng; restore = onCleanup(@()rng(saved)); %#ok<NASGU>
signal = wdr_generate_lfm(cfg,0,[0 0]); state = rng;
wdr_dpcp_run_method(signal,cfg,1);
rng(state); wdr_dpcp_run_method(signal,cfg,2);
end

function result = summarize_result(result)
nSnr = numel(result.snrDb);
result.mse = reshape(mean(result.ifError,1,'omitnan'),nSnr,2);
result.mseDb = 10*log10(result.mse);
result.meanTotalSeconds = reshape(mean(result.totalSeconds,1,'omitnan'),nSnr,2);
result.runtimeRatio = result.meanTotalSeconds(:,2)./result.meanTotalSeconds(:,1);
fields = {'localAttempts','innerIterations','extraScoreEvaluations','acceptedRefinements'};
for k = 1:numel(fields)
    values = result.diagnostics.(fields{k});
    result.meanDiagnostics.(fields{k}) = nan(nSnr,1);
    for s = 1:nSnr
        completed = result.completedTrials(s);
        if completed>0
            result.meanDiagnostics.(fields{k})(s) = mean(values(1:completed,s));
        end
    end
end
end
