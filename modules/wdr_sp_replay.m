function replay = wdr_sp_replay(result,snrIndex,trial)
% 按保存的随机状态重放任意试验，不创建图片、不更改调用者的随机状态。
% 示例：load('结果.mat','result'); replay=wdr_sp_replay(result,5,17);
saved = rng; restore = onCleanup(@()rng(saved)); %#ok<NASGU>
assert(trial>=1 && trial<=result.completedTrials(snrIndex),'该次试验尚未完成。');
rng(result.trialRngState{trial,snrIndex});
signal = wdr_generate_lfm(result.cfg,result.snrDb(snrIndex)); state = rng;
replay.signal = signal;
replay.baseline = wdr_sp_run_method(signal,result.cfg,1);
rng(state); replay.improved = wdr_sp_run_method(signal,result.cfg,2);
replay.matchesSaved = ...
    isequal([replay.baseline.estimate.bestIteration replay.improved.estimate.bestIteration], ...
    reshape(double(result.bestCandidateIndex(trial,snrIndex,:)),1,2));
end
