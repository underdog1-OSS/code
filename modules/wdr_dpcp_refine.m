function refined = wdr_dpcp_refine(a,b,data)
% 当前候选线暖启动的局部DPCP。固定一致集，几何回溯内不计算相干J。
opt = data.options;
refined = struct('a',a,'b',b,'valid',false,'changed',false, ...
    'inlierCount',0,'iterations',0,'backtrackEvaluations',0, ...
    'initialObjective',NaN,'finalObjective',NaN,'reason','insufficient_inliers');
mask = abs(data.ridge-(a*data.time+b))<=data.threshold;
refined.inlierCount = nnz(mask);
if refined.inlierCount<opt.minInliers, return; end
z = data.z(:,mask);
alpha = a*data.timeScale/data.frequencyScale;
beta = b/data.frequencyScale;
h = [-alpha;1;-beta]; h = h/norm(h);
objective = mean(abs(z.'*h));
refined.valid = true;
refined.initialObjective = objective; refined.finalObjective = objective;
refined.reason = 'iteration_limit'; step = opt.initialStep;
for k = 1:opt.maxIterations
    if objective<=opt.absoluteTolerance
        refined.reason = 'absolute_tolerance'; break;
    end
    residual = z.'*h;
    gradient = z*sign(residual)/size(z,2);
    accepted = false; trialStep = step;
    for attempt = 1:opt.maxBacktracks
        update = h-trialStep*gradient;
        lengthUpdate = norm(update);
        refined.backtrackEvaluations = refined.backtrackEvaluations+1;
        if isfinite(lengthUpdate) && lengthUpdate>eps
            trial = update/lengthUpdate;
            trialObjective = mean(abs(z.'*trial));
            if isfinite(trialObjective) && trialObjective<objective
                accepted = true; break;
            end
        end
        trialStep = trialStep*opt.backtrackFactor;
    end
    if ~accepted
        refined.reason = 'no_descent'; break;
    end
    previous = objective; objective = trialObjective;
    h = trial; step = trialStep;
    refined.iterations = refined.iterations+1;
    refined.finalObjective = objective;
    if previous-objective<=opt.relativeTolerance*max(previous,opt.absoluteTolerance)
        refined.reason = 'relative_tolerance'; break;
    end
end
% 无实际迭代时直接返回原参数，避免往返坐标转换引入微小变化。
if refined.iterations==0, return; end
if abs(h(2))<opt.minAbsQ
    refined.valid = false; refined.reason = 'near_vertical'; return;
end
newA = -data.frequencyScale*h(1)/(data.timeScale*h(2));
newB = -data.frequencyScale*h(3)/h(2);
if ~isfinite(newA) || ~isfinite(newB)
    refined.valid = false; refined.reason = 'nonfinite_parameters'; return;
end
refined.a = newA; refined.b = newB;
refined.changed = newA~=a || newB~=b;
end
