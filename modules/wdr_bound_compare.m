function result = wdr_bound_compare(cfg)
% 五方法配对实验；分别重新计时完整管线，保持基线全局随机流不变。
validateattributes(cfg.mList,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.trials,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.snrDb,{'numeric'},{'real','finite','vector','nonempty'});
validateattributes(cfg.oshea.windowLength,{'numeric'}, ...
    {'scalar','integer','positive','<=',cfg.nSamples-2});
assert(mod(cfg.oshea.windowLength,2)==1,'O''Shea移动平均长度必须为奇数。');
validateattributes(cfg.success.thresholdBins,{'numeric'},{'real','scalar','positive','finite'});
assert(exist('awgn','file')~=0,'需要Communications Toolbox中的awgn函数。');
cfg = prepare_output(cfg);
validationStream = RandStream('mt19937ar','Seed',cfg.bound.validationSeed);
if cfg.warmup, warmup_methods(cfg,validationStream); end
rng(cfg.seed);
n = cfg.trials; nSnr = numel(cfg.snrDb); nMethods = 5;
result.cfg = cfg; result.initialRngState = rng;
result.methodNames = {'WD-RANSAC（原J）','峰点评分（全量）','峰点评分（上界拒绝）', ...
    '上界峰点评分 + O''Shea','原J + O''Shea'};
result.scoreTypes = {'coherent_amplitude_J','bounded_peak_score','bounded_peak_score', ...
    'coherent_J_after_peak_selection_and_refinement','coherent_J_after_J_selection_and_refinement'};
result.coarseScoreTypes = {'coherent_amplitude_J','bounded_peak_score','bounded_peak_score', ...
    'bounded_peak_score','coherent_amplitude_J'};
result.snrDb = cfg.snrDb(:); result.status = 'running';
result.completedTrials = zeros(nSnr,1); result.completedSnr = 0;
result.ifError = nan(n,nSnr,nMethods); result.totalSeconds = nan(n,nSnr,nMethods);
result.estimatedA = nan(n,nSnr,nMethods); result.estimatedB = nan(n,nSnr,nMethods);
result.bestScore = nan(n,nSnr,nMethods); result.bestCandidate = nan(n,nSnr,nMethods);
result.coarseEstimatedA = nan(n,nSnr,nMethods); result.coarseEstimatedB = nan(n,nSnr,nMethods);
result.coarseSelectionScore = nan(n,nSnr,nMethods);
% bestCandidate始终指向粗模型来源，精化后的参数不必属于原候选集。
result.refinement.parentMethod = [0 0 0 3 1];
for field = {'attempted','valid','usedRefinement','reusedCoarseJ'}
    result.refinement.(field{1}) = false(n,nSnr,nMethods);
end
for field = {'coarseJ','fineJ','finalJ','fineA','fineB','deltaA','deltaB','refinementCount'}
    result.refinement.(field{1}) = nan(n,nSnr,nMethods);
end
result.trueA = nan(n,nSnr); result.trueB = nan(n,nSnr);
result.rngStateAtSnr = cell(nSnr,1); result.validationStateAtSnr = cell(nSnr,1);
for field = {'wdSeconds','ridgeSeconds','estimatorSeconds','coarseEstimatorSeconds','refinementSeconds'}
    result.timing.(field{1}) = nan(n,nSnr,nMethods);
end
for field = {'scoreTerms','fullScoreTerms','savedFraction','completedCandidates', ...
        'rejectedCandidates','promotions','fullScoreGap', ...
        'skippedBoundChecks','executedBoundChecks'}
    result.diagnostics.(field{1}) = nan(n,nSnr);
end
result.diagnostics.sameWinner = false(n,nSnr);
result.diagnostics.executionOrder = zeros(n,nSnr,nMethods,'uint8');
result.environment = struct('matlab',version,'computer',computer,'communications',ver('comm'));
names = {'wdr_config','wdr_distribution','wdr_ridge','wdr_generate_lfm', ...
    'wdr_sample_pairs','wdr_estimate','wdr_bound_config','wdr_bound_estimate', ...
    'wdr_bound_run_method','wdr_bound_compare','wdr_bound_plot','wdr_bound_metrics', ...
    'wdr_oshea_refine','wdr_oshea_finalize'};
result.sourceFiles = repmat(struct('name','','text',''),1,numel(names));
for k = 1:numel(names)
    result.sourceFiles(k).name = [names{k} '.m'];
    result.sourceFiles(k).text = fileread(which(names{k}));
end
wallTimer = tic;
try
    for s = 1:nSnr
        result.rngStateAtSnr{s} = rng;
        result.validationStateAtSnr{s} = validationStream.State;
        for trial = 1:n
            signal = wdr_generate_lfm(cfg,cfg.snrDb(s));
            estimationState = rng; validationState = validationStream.State;
            % 轮换五方法的先后位置，不消耗任何额外随机数。
            order = mod((0:nMethods-1)+mod(trial+s-2,nMethods),nMethods)+1;
            runs = cell(1,nMethods); states = cell(1,nMethods);
            validationStates = cell(1,nMethods);
            for method = order
                rng(estimationState);
                validationStream.State = validationState;
                runs{method} = wdr_bound_run_method(signal,cfg,method,validationStream);
                states{method} = rng;
                validationStates{method} = validationStream.State;
            end
            for method = 2:nMethods
                assert(isequal(states{1},states{method}), ...
                    '方法%d改变了基线全局随机数消耗顺序。',method);
                assert(isequal(runs{1}.estimate.candidatePairs,runs{method}.estimate.candidatePairs), ...
                    '方法%d的候选点对不同（M=%d）。',method,cfg.mList);
            end
            for method = [3 4]
                assert(isequal(validationStates{2},validationStates{method}) && ...
                    isequal(runs{2}.estimate.diagnostics.validationOrder, ...
                    runs{method}.estimate.diagnostics.validationOrder), ...
                    '方法%d使用了不同的峰点验证顺序。',method);
            end
            assert(isequal(validationStates{1},validationStates{5}), ...
                '原J的最终精化改变了验证随机流。');
            for method = [4 5]
                parent = result.refinement.parentMethod(method);
                coarse = runs{method}.coarse; reference = runs{parent}.coarse;
                assert(coarse.bestIteration==reference.bestIteration && ...
                    coarse.a==reference.a && coarse.b==reference.b && ...
                    abs(coarse.score-reference.score)<=1e-10*max(1,abs(reference.score)), ...
                    '方法%d精化的不是对应父方法的最终胜出直线。',method);
                assert(runs{method}.refinement.refinementCount==1 && ...
                    runs{method}.refinement.finalJ>=runs{method}.refinement.coarseJ, ...
                    '方法%d没有满足只精化一次、最终J不降低的验收规则。',method);
            end
            rng(states{1});
            validationStream.State = validationStates{2};
            exhaustive = runs{2}.estimate; bounded = runs{3}.estimate;
            gap = abs(exhaustive.score-bounded.score);
            sameWinner = exhaustive.bestIteration==bounded.bestIteration;
            assert(gap<=bounded.diagnostics.scoreTolerance && sameWinner, ...
                '上界拒绝与全量峰点评分选优不同：SNR=%g，trial=%d，分差=%g。', ...
                cfg.snrDb(s),trial,gap);
            assert(all(exhaustive.candidateScores(bounded.rejected)<= ...
                bounded.score+bounded.diagnostics.scoreTolerance), ...
                '拒绝的候选包含更高完整峰点评分。');
            result.trueA(trial,s) = signal.a; result.trueB(trial,s) = signal.b;
            for method = 1:nMethods
                estimate = runs{method}.estimate;
                omegaHat = estimate.a*cfg.tWd+estimate.b;
                result.ifError(trial,s,method) = mean((omegaHat-signal.omegaTrue).^2);
                result.totalSeconds(trial,s,method) = runs{method}.totalSeconds;
                result.estimatedA(trial,s,method) = estimate.a;
                result.estimatedB(trial,s,method) = estimate.b;
                result.bestScore(trial,s,method) = estimate.score;
                result.bestCandidate(trial,s,method) = estimate.bestIteration;
                result.coarseEstimatedA(trial,s,method) = runs{method}.coarse.a;
                result.coarseEstimatedB(trial,s,method) = runs{method}.coarse.b;
                result.coarseSelectionScore(trial,s,method) = runs{method}.coarse.score;
                for field = {'wdSeconds','ridgeSeconds','estimatorSeconds', ...
                        'coarseEstimatorSeconds','refinementSeconds'}
                    result.timing.(field{1})(trial,s,method) = runs{method}.stage.(field{1});
                end
                for field = {'attempted','valid','usedRefinement','reusedCoarseJ', ...
                        'coarseJ','fineJ','finalJ','fineA','fineB','deltaA','deltaB','refinementCount'}
                    result.refinement.(field{1})(trial,s,method) = runs{method}.refinement.(field{1});
                end
            end
            for field = {'scoreTerms','fullScoreTerms','savedFraction', ...
                    'completedCandidates','rejectedCandidates','promotions', ...
                    'skippedBoundChecks','executedBoundChecks'}
                result.diagnostics.(field{1})(trial,s) = bounded.diagnostics.(field{1});
            end
            result.diagnostics.fullScoreGap(trial,s) = gap;
            result.diagnostics.sameWinner(trial,s) = sameWinner;
            result.diagnostics.executionOrder(trial,s,:) = reshape(uint8(order),1,1,nMethods);
            result.completedTrials(s) = trial;
            if cfg.showProgress && (trial==1 || mod(trial,50)==0 || trial==n)
                fprintf('SNR=%5.1f dB：%d/%d；安全拒绝%d/%d；峰点评分项省%.1f%%。\n', ...
                    cfg.snrDb(s),trial,n,bounded.diagnostics.rejectedCandidates, ...
                    cfg.mList,100*bounded.diagnostics.savedFraction);
            end
        end
        result.completedSnr = s; result = summarize_result(result);
        result.finalRngState = rng; result.finalValidationState = validationStream.State;
        result.elapsedSeconds = toc(wallTimer);
        if cfg.showProgress
            for method = 1:nMethods
                fprintf(['  %d.%s：MSE=%.3f dB；成功率=%.1f%%（%d/%d）；' ...
                    '成功条件MSE=%.3f dB；完整耗时=%.3f ms。\n'], ...
                    method,result.methodNames{method},result.mseDb(s,method), ...
                    100*result.success.probability(s,method), ...
                    result.success.count(s,method),result.success.evaluatedCount(s,method), ...
                    result.success.conditionalMseDb(s,method), ...
                    1e3*result.meanTotalSeconds(s,method));
                if method>=4
                    fprintf('    精化与J验收平均%.3f ms；采用精化比例%.1f%%。\n', ...
                        1e3*result.meanRefinementSeconds(s,method), ...
                        100*result.refinement.acceptedFraction(s,method));
                end
            end
            fprintf('  每次估计平均跳过%.2f次、执行%.2f次整批上界检查。\n', ...
                result.meanSkippedBoundChecks(s),result.meanExecutedBoundChecks(s));
        end
    end
    result.status = 'complete'; result = summarize_result(result);
    result.finalRngState = rng; result.finalValidationState = validationStream.State;
    result.elapsedSeconds = toc(wallTimer);
catch exception
    result.status = 'failed'; result = summarize_result(result);
    result.finalRngState = rng; result.finalValidationState = validationStream.State;
    result.elapsedSeconds = toc(wallTimer);
    result.failure = struct('identifier',exception.identifier,'message',exception.message);
    rethrow(exception);
end
end

function cfg = prepare_output(cfg)
if ~(cfg.saveResults || cfg.saveFigure), return; end
assert(isfolder(cfg.outputDir),'请先创建对应结果文件夹：%s',cfg.outputDir);
stamp = char(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
stem = sprintf('WD_RANSAC_vs_PeakBound_OShea_M%d_%dtrials_%s',cfg.mList,cfg.trials,stamp);
if cfg.saveResults
    if isempty(cfg.resultFile)
        matDir = fullfile(cfg.outputDir,'MAT');
        assert(isfolder(matDir),'请先创建MAT文件夹：%s',matDir);
        cfg.resultFile = fullfile(matDir,[stem '.mat']);
    end
    assert(isfolder(fileparts(cfg.resultFile)), ...
        'MAT保存目录不存在：%s',fileparts(cfg.resultFile));
    assert(~isfile(cfg.resultFile),'MAT文件已存在，请更换文件名：%s',cfg.resultFile);
end
if cfg.saveFigure
    if isempty(cfg.figureFile), cfg.figureFile = fullfile(cfg.outputDir,[stem '.png']); end
    assert(isfolder(fileparts(cfg.figureFile)) && ~isfile(cfg.figureFile), ...
        'PNG父目录不存在或目标文件已存在，请更换文件名。');
end
end

function warmup_methods(cfg,validationStream)
saved = rng; savedValidation = validationStream.State;
restore = onCleanup(@()restore_streams(saved,validationStream,savedValidation));
signal = wdr_generate_lfm(cfg,0,[0 0]); state = rng;
for method = 1:5
    rng(state); validationStream.State = savedValidation;
    wdr_bound_run_method(signal,cfg,method,validationStream);
end
end

function restore_streams(state,stream,validationState)
rng(state); stream.State = validationState;
end

function result = summarize_result(result)
nSnr = numel(result.snrDb);
nMethods = numel(result.methodNames);
result.mse = reshape(mean(result.ifError,1,'omitnan'),nSnr,nMethods);
result.mseDb = 10*log10(result.mse);
result.meanTotalSeconds = reshape(mean(result.totalSeconds,1,'omitnan'),nSnr,nMethods);
result.meanRefinementSeconds = reshape(mean(result.timing.refinementSeconds,1,'omitnan'),nSnr,nMethods);
result.refinement.acceptedFraction = reshape( ...
    sum(result.refinement.usedRefinement,1)./sum(result.refinement.attempted,1),nSnr,nMethods);
result.runtimeRatioToJ = result.meanTotalSeconds./result.meanTotalSeconds(:,1);
result.runtimeRatioBoundToFull = result.meanTotalSeconds(:,3)./result.meanTotalSeconds(:,2);
result.meanSavedFraction = mean(result.diagnostics.savedFraction,1,'omitnan').';
result.meanRejectedCandidates = mean(result.diagnostics.rejectedCandidates,1,'omitnan').';
result.meanSkippedBoundChecks = mean(result.diagnostics.skippedBoundChecks,1,'omitnan').';
result.meanExecutedBoundChecks = mean(result.diagnostics.executedBoundChecks,1,'omitnan').';
result = wdr_bound_metrics(result);
end

