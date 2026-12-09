function result = wdr_bound_metrics(result,thresholdBins)
% 仅作计时外的误差统计；也可处理已有MAT，不调用估计器或消耗随机数。
% 成功事件：中心评价时刻的最终IF RMSE <= thresholdBins个实际WD频率格。
if nargin<2
    if isfield(result.cfg,'success') && isfield(result.cfg.success,'thresholdBins')
        thresholdBins = result.cfg.success.thresholdBins;
    else
        thresholdBins = 1; % 兼容旧MAT；工程评价门限，不是算法内的tau。
    end
end
validateattributes(thresholdBins,{'numeric'},{'real','scalar','positive','finite'});
frequencyStep = result.cfg.omegaGrid(2)-result.cfg.omegaGrid(1);
validateattributes(frequencyStep,{'numeric'},{'real','scalar','positive','finite'});
nTrials = size(result.ifError,1);
nSnr = numel(result.snrDb); nMethods = numel(result.methodNames);
assert(size(result.ifError,2)==nSnr && size(result.ifError,3)==nMethods, ...
    '逐次IF误差的SNR或方法维度不匹配。');
validateattributes(result.completedTrials,{'numeric'}, ...
    {'real','finite','vector','numel',nSnr,'integer','>=',0,'<=',nTrials});
result.cfg.success.thresholdBins = thresholdBins;
result.ifRmse = sqrt(result.ifError);
result.success.thresholdBins = thresholdBins;
result.success.frequencyStepRadPerSecond = frequencyStep;
result.success.thresholdRadPerSecond = thresholdBins*frequencyStep;
result.success.thresholdHz = result.success.thresholdRadPerSecond/(2*pi);
result.success.criterion = 'final_IF_RMSE_leq_threshold';
result.success.definition = ...
    '中心评价时刻的最终IF RMSE不超过固定门限；不是完整接收机捕获判决。';
result.success.conditionalDefinition = ...
    '各方法自身成功试验的线性域IF MSE均值，最后转dB；无成功样本记NaN。';
% 未完成试验不计入分母；已完成但误差非有限的试验按失败计。
evaluated = repmat((1:nTrials)'<=result.completedTrials(:).',1,1,nMethods);
result.success.mask = evaluated & isfinite(result.ifError) & result.ifError>=0 & ...
    result.ifRmse<=result.success.thresholdRadPerSecond;
result.success.evaluatedCount = repmat(result.completedTrials(:),1,nMethods);
result.success.count = reshape(sum(result.success.mask,1),nSnr,nMethods);
result.success.failureCount = result.success.evaluatedCount-result.success.count;
result.success.probability = result.success.count./result.success.evaluatedCount;
conditionalErrors = result.ifError;
conditionalErrors(~result.success.mask) = NaN;
result.success.conditionalMse = reshape(mean(conditionalErrors,1,'omitnan'),nSnr,nMethods);
result.success.conditionalMseDb = 10*log10(result.success.conditionalMse);
end
