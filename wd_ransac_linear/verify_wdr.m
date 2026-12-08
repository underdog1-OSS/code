function checks = verify_wdr(cfg)
% 与固定参考实现逐项核对；可直接运行，不产生图或输出文件。
% 文件末尾的参考函数仅用于回归检查。
% 不把这些参考函数用于正式估计，只用于检查模块化是否改变运算或随机流。
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir),'modules'));
if nargin<1, cfg = wdr_config; end
if exist('awgn','file')==0
    error('数值检查需要awgn函数及Communications Toolbox。');
end
savedRng = rng;
restore = onCleanup(@()rng(savedRng)); %#ok<NASGU>
checks = struct;

%% 1. 检查linspace频率网格及周期端点。
assert(numel(cfg.t)==512 && numel(cfg.tWd)==256 && ...
    isequal(cfg.lag,-128:127) && numel(cfg.omegaGrid)==256, ...
    '采样、中心区间、延迟或频率维度不匹配。');
expectedGrid = linspace(-cfg.omegaLimit,cfg.omegaLimit,256);
assert(isequal(cfg.omegaGrid,expectedGrid) && ...
    max(abs(cfg.wdKernel(1,:)-cfg.wdKernel(end,:)))<1e-10, ...
    '当前配置需要使用双端点linspace网格。');
checks.sourceGrid = true;

%% 2. 高斯抽样与原函数逐项一致，连同调用后随机数状态一起比较。
% 较短的可选区间用于充分覆盖越界拒绝和重复时刻重抽两个分支。
rng(37);
actualPairs = wdr_sample_pairs(12,80,cfg);
actualState = rng;
rng(37);
i = reference_indices(80,12,cfg.gaussianStdIndex);
j = reference_indices(80,12,cfg.gaussianStdIndex);
same = i==j;
while any(same)
    j(same) = reference_indices(sum(same),12,cfg.gaussianStdIndex);
    same = i==j;
end
swap = i>j; temporary = i(swap); i(swap) = j(swap); j(swap) = temporary;
assert(isequal(actualPairs,[i;j]) && isequal(actualState,rng), ...
    '模块化抽样与原程序的点对或随机数消耗顺序不同。');
checks.sourceSampling = true;

%% 3. 小规模完整实验与原程序对照，覆盖跨SNR连续随机流和评分分块边界。
testCfg = cfg; testCfg.trials = 2; testCfg.snrDb = [-5 5];
testCfg.mList = [10 100 503]; testCfg.showProgress = false;
actual = wdr_monte_carlo(testCfg);
rng(testCfg.seed);
for s = 1:numel(testCfg.snrDb)
    referenceWdErrors = zeros(1,testCfg.trials);
    referenceErrors = zeros(numel(testCfg.mList),testCfg.trials);
    for trial = 1:testCfg.trials
        [a,b] = reference_parameters(testCfg.omegaLimit);
        clean = exp(1j*(0.5*a*testCfg.t.^2+b*testCfg.t));
        noisy = awgn(clean,testCfg.snrDb(s),'measured');
        truth = a*testCfg.tWd+b;
        [ridge,aPrefix,bPrefix] = reference_estimator(noisy,testCfg.t, ...
            testCfg.centerIndices,testCfg.tWd,testCfg.omegaGrid,testCfg.wdKernel, ...
            testCfg.lag,max(testCfg.mList),testCfg.gaussianStdIndex);
        referenceWdErrors(trial) = mean((ridge-truth).^2);
        for k = 1:numel(testCfg.mList)
            m = testCfg.mList(k);
            estimate = aPrefix(m)*testCfg.tWd+bPrefix(m);
            referenceErrors(k,trial) = mean((estimate-truth).^2);
            assert(abs(actual.estimatedA(trial,s,k)-aPrefix(m))<1e-10 && ...
                abs(actual.estimatedB(trial,s,k)-bPrefix(m))<1e-10, ...
                '与原程序的前缀最优参数不一致。');
        end
        assert(actual.trueA(trial,s)==a && actual.trueB(trial,s)==b, ...
            '与原程序的真实参数不同，随机流可能已改变。');
        assert(abs(actual.wdError(trial,s)-referenceWdErrors(trial))< ...
            1e-10*max(1,referenceWdErrors(trial)), 'WD误差与原程序不同。');
        actualErrors = reshape(actual.ransacError(trial,s,:),[],1);
        assert(all(abs(actualErrors-referenceErrors(:,trial))< ...
            1e-10*max(1,referenceErrors(:,trial))), 'RANSAC误差与原程序不同。');
    end
    assert(abs(actual.wdMse(s)-mean(referenceWdErrors))<1e-10*max(1,actual.wdMse(s)) && ...
        all(abs(actual.ransacMse(s,:).'-mean(referenceErrors,2))< ...
        1e-10*max(1,mean(referenceErrors,2))), 'MSE平均顺序与原程序不同。');
end
assert(isequal(actual.finalRngState,rng), '完整实验结束后的随机状态与原程序不同。');
checks.sourceEndToEnd = true;

%% 4. 独立指数逐项求和检查WD符号、频率与时间索引。
[wd,omega,time] = wdr_distribution(noisy,cfg);
for col = [1 128 256]
    center = cfg.centerIndices(col);
    products = noisy(center+cfg.lag).*conj(noisy(center-cfg.lag));
    for row = [1 64 128 129 180 256]
        direct = sum(products.*exp(-1j*2*omega(row)*(cfg.lag*cfg.dt)));
        assert(abs(wd(row,col)-direct)<1e-9*max(1,abs(direct)), ...
            'WD矩阵乘法与逐项指数加权求和不同。');
    end
end
assert(isequal(time,cfg.tWd),'WD时间轴与中心评价区间不同。');
checks.directWdSum = true;

%% 5. 同分候选保留最先出现者；评分使用所有512个原始样本。
pairs = [1 40 100;256 210 180];
constantRidge = ones(1,numel(cfg.tWd))*cfg.omegaGrid(180);
constantSignal = exp(1j*cfg.omegaGrid(180)*cfg.t);
exact = wdr_estimate(constantSignal,cfg.t,cfg.tWd,constantRidge,[1 3],cfg,pairs);
assert(max(abs(exact.score-cfg.nSamples))<1e-8, '全信号相干评分不正确。');
tied = wdr_estimate(zeros(size(constantSignal)),cfg.t,cfg.tWd,constantRidge,[1 3],cfg,pairs);
assert(all(tied.bestIteration==1) && all(tied.score==0), ...
    '严格同分时必须保留最先出现的候选。');
checks.tieAndCoherentScore = true;
checks.passed = true;
fprintf('基线检查通过：原网格、原抽样、原程序端到端、WD直接求和与同分规则。\n');
end

% 以下为独立参考实现，仅用于数值回归检查。
function [a_true, b_true] = reference_parameters(omega_limit)
    while true
        a_candidate = (2*rand - 1) * 2 * omega_limit;
        b_candidate = (2*rand - 1) * omega_limit;
        omega_left  = b_candidate - 0.5 * a_candidate;
        omega_right = b_candidate + 0.5 * a_candidate;
        if abs(omega_left) <= omega_limit && abs(omega_right) <= omega_limit
            a_true = a_candidate;
            b_true = b_candidate;
            break;
        end
    end
end
function [omega_ridge, a_hat_prefix, b_hat_prefix] = ...
    reference_estimator( ...
    x_noisy, t_all, idx_eval, t_eval, ...
    omega_grid, E_WD, lag_vec, M_max, sigma_index)
    WD = reference_distribution(x_noisy, idx_eval, E_WD, lag_vec);
    [~, max_idx] = max(abs(WD), [], 1);
    omega_ridge = omega_grid(max_idx);
    [a_array, b_array] = reference_candidates( ...
        t_eval, omega_ridge, M_max, sigma_index);
    Jm = reference_score(a_array, b_array, x_noisy, t_all);
    a_hat_prefix = zeros(1, M_max);
    b_hat_prefix = zeros(1, M_max);
    best_J = -inf;
    best_a = 0;
    best_b = 0;
    for m = 1:M_max
        if Jm(m) > best_J
            best_J = Jm(m);
            best_a = a_array(m);
            best_b = b_array(m);
        end
        a_hat_prefix(m) = best_a;
        b_hat_prefix(m) = best_b;
    end
end
function WD = reference_distribution(x_noisy, idx_eval, E_WD, lag_vec)
    N_lag = length(lag_vec);
    N_eval = length(idx_eval);
    P = zeros(N_lag, N_eval);
    for ilag = 1:N_lag
        lag = lag_vec(ilag);
        idx_plus  = idx_eval + lag;
        idx_minus = idx_eval - lag;
        P(ilag, :) = x_noisy(idx_plus) .* conj(x_noisy(idx_minus));
    end
    WD = E_WD * P;
end
function [a_array, b_array] = reference_candidates( ...
    t_eval, omega_ridge, M, sigma_index)
    N_eval = length(t_eval);
    idx1 = reference_indices(M, N_eval, sigma_index);
    idx2 = reference_indices(M, N_eval, sigma_index);
    same_pos = (idx1 == idx2);
    while any(same_pos)
        idx2(same_pos) = reference_indices(sum(same_pos), N_eval, sigma_index);
        same_pos = (idx1 == idx2);
    end
    swap_pos = idx1 > idx2;
    tmp = idx1(swap_pos);
    idx1(swap_pos) = idx2(swap_pos);
    idx2(swap_pos) = tmp;
    t1 = t_eval(idx1);
    t2 = t_eval(idx2);
    omega1 = omega_ridge(idx1);
    omega2 = omega_ridge(idx2);
    a_array = (omega2 - omega1) ./ (t2 - t1);
    b_array = omega1 - a_array .* t1;
end
function idx = reference_indices(num, N_eval, sigma_index)
    mu = (N_eval + 1) / 2;
    idx = zeros(1, num);
    count = 0;
    while count < num
        need = num - count;
        cand = round(mu + sigma_index * randn(1, 3*need));
        cand = cand(cand >= 1 & cand <= N_eval);
        take_num = min(need, length(cand));
        if take_num > 0
            idx(count+1 : count+take_num) = cand(1:take_num);
            count = count + take_num;
        end
    end
end
function Jm = reference_score(a_array, b_array, x_noisy, t_all)
    M = length(a_array);
    Jm = zeros(1, M);
    x_col = x_noisy(:);
    block_size = 500;
    num_block = ceil(M / block_size);
    for ib = 1:num_block
        id1 = (ib-1)*block_size + 1;
        id2 = min(ib*block_size, M);
        a_block = a_array(id1:id2).';
        b_block = b_array(id1:id2).';
        phase_block = 0.5 * a_block * (t_all.^2) + b_block * t_all;
        J_block = abs(exp(-1j * phase_block) * x_col);
        Jm(id1:id2) = J_block.';
    end
end
