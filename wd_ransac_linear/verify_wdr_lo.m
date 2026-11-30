function checks = verify_wdr_lo
% 师兄算法的独立数值检查：可直接点击运行，也由run_lo_compare先执行。
% 只检查公式、维度、单位及判决分支，不绘图、不写文件、不跑正式统计。
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(scriptDir),'modules'));
previousRng = rng;
restoreRng = onCleanup(@()rng(previousRng)); %#ok<NASGU>
rng(6137,'twister');
cfg = wdr_config('paper');
checks = struct;

%% 1. 式(3)：把FFT结果与逐项指数加权求和直接比较，包含复数虚部。
x = randn(cfg.nSamples,1)+1j*randn(cfg.nSamples,1);
[wd,omega,tWd] = wdr_lo_distribution(x,cfg);
lag = (-cfg.wdLength/2:cfg.wdLength/2-1).';
for col = [1 37 128 256]
    center = cfg.centerIndices(col);
    product = x(center+lag).*conj(x(center-lag));
    direct = exp(-2j*omega*(lag.'*cfg.dt))*product;
    assert(max(abs(wd(:,col)-direct))<1e-9*max(1,max(abs(direct))), ...
        '论文WD的FFT实现与式(3)直接求和不一致。');
end
assert(max(abs(imag(wd(:))))>1e-8, ...
    '此随机输入的有限延迟WD应保留虚部，不能强制取实部。');
checks.wdDirectSum = true;

%% 2. 表1：频率轴、时间轴、格点间隔和有效边界。
assert(isequal(size(wd),[256 256]) && numel(tWd)==256 && ...
    abs(tWd(1)+0.5)<1e-12 && abs(tWd(end)-(0.5-cfg.dt))<1e-12 && ...
    abs(omega(1)+128*pi)<1e-10 && abs(omega(end)-127*pi)<1e-10 && ...
    max(abs(diff(omega)-pi))<1e-10, ...
    '论文WD的时间轴、频率轴或格点间隔错误。');
checks.axesAndBoundaries = true;

%% 3. 无噪声正负频率及线性调频：核对符号、频率换算和取峰量化误差。
for bin = [-64 23]
    clean = wdr_generate_lfm(cfg,Inf,[0 bin*pi]);
    [cleanWd,cleanOmega] = wdr_lo_distribution(clean.x,cfg);
    cleanRidge = wdr_ridge(abs(cleanWd),cleanOmega);
    assert(max(abs(cleanRidge-bin*pi))<1e-10, ...
        '无噪声单频信号的频率符号或格点换算错误。');
end
clean = wdr_generate_lfm(cfg,Inf,[220 -70]);
[cleanWd,cleanOmega] = wdr_lo_distribution(clean.x,cfg);
cleanRidge = wdr_ridge(abs(cleanWd),cleanOmega);
assert(max(abs(cleanRidge-clean.omegaTrue))<=pi/2+1e-9, ...
    '无噪声线性调频的峰点误差超过半个频率格点。');
checks.noiselessRidge = true;

%% 4. 式(10)(16)(17)：手算加权直线解，并用独立的加权和公式复核。
t = [0;1;2]; y = [0;1;1]; w = [1;2;1];
[a,b,fit] = wdr_weighted_line_fit(t,y,w);
s0 = sum(w); st = sum(w.*t); sy = sum(w.*y);
stt = sum(w.*t.^2); sty = sum(w.*t.*y);
d = s0*stt-st^2;
aDirect = (s0*sty-st*sy)/d;
bDirect = (stt*sy-st*sty)/d;
assert(fit.applied && abs(a-0.5)<1e-12 && abs(b-0.25)<1e-12 && ...
    abs(a-aDirect)<1e-12 && abs(b-bDirect)<1e-12, ...
    'WLS未正确最小化sum(w*r^2)，或误将权重平方。');
[aScaled,bScaled] = wdr_weighted_line_fit(t,y,7*w);
[aZero,bZero] = wdr_weighted_line_fit([t;3],[y;999],[w;0]);
assert(max(abs([aScaled-a bScaled-b aZero-a bZero-b]))<1e-12, ...
    '权重的公共比例或零权重点不应改变WLS解。');
checks.weightedLeastSquares = true;

%% 5. 式(6)(7)：用独立的逐样本求和核对斜率、截距及全信号相干评分。
ridge = 20*sin(3*tWd)+17*tWd;
pairs = [1 2 40;256 210 180];
raw = wdr_estimate(x,cfg.t,tWd,ridge,3,cfg,pairs);
manual = zeros(1,3);
for k = 1:3
    i = pairs(1,k); j = pairs(2,k);
    aManual = (ridge(j)-ridge(i))/(tWd(j)-tWd(i));
    bManual = ridge(i)-aManual*tWd(i);
    manual(k) = abs(sum(x.*exp(-1j*(aManual*cfg.t.^2/2+bManual*cfg.t))));
    assert(abs(raw.candidateA(k)-aManual)<1e-10 && ...
        abs(raw.candidateB(k)-bManual)<1e-10, '两点模型的参数计算错误。');
end
assert(max(abs(manual-raw.candidateScores))<1e-9, ...
    '相干评分必须使用全部512个样本，且不能错误地对x作共轭转置。');
checks.fullSignalScore = true;

%% 6. 图1的关键分支：重估J低于本轮原始J、但高于旧历史J时仍接受。
% 三个峰点为(0,0)、(1,0)、(2,1)，先抽前两点得到a=b=0，原始J=3。
% tau=2时权重为[1,1,9/16]，手算WLS解a=27/61、b=-9/61。
% 重估J小于3，但第1轮旧历史J=-Inf，所以按图1必须接受它。
smallCfg = cfg; smallCfg.mList = 1; smallCfg.loTau = 2;
smallX = ones(3,1); smallT = [0;1;2]; smallRidge = [0;0;1];
one = wdr_lo_estimate(smallX,smallT,smallT,smallRidge,ones(3,1),smallCfg,[1;2]);
assert(one.loTriggerCount==1 && one.loFitCount==1 && one.loAcceptedCount==1 && ...
    one.loAcceptedBelowRawCount==1 && one.score<one.rawBestScore && ...
    abs(one.a-27/61)<1e-10 && abs(one.b+9/61)<1e-10, ...
    '图1分支错误：不能提前把旧历史J改成本轮原候选J。');
% 第2轮允许再次抽同一对点；原始J=3又超过当前历史J。
% 此时重估J等于旧历史J，严格大于条件不成立，应保留原候选。
smallCfg.mList = 2;
two = wdr_lo_estimate(smallX,smallT,smallT,smallRidge,ones(3,1), ...
    smallCfg,[1 1;2 2]);
assert(isequal(two.triggerFlags,[true true]) && ...
    isequal(two.acceptedFlags,[true false]) && abs(two.score-3)<1e-12 && ...
    two.additionalScoreCount==2 && two.totalScoreCount==4, ...
    '图1的历史更新时机、平分判决或实际评分次数错误。');
checks.flowchartBranches = true;

%% 7. 退化情况只保留本轮原候选，不重抽、不删除试验。
[~,~,fit] = wdr_weighted_line_fit([0;0],[1;2],[1;1]);
assert(~fit.applied,'相同时刻不能确定直线斜率。');
[~,~,fit] = wdr_weighted_line_fit([0;1],[1;2],[0;1]);
assert(~fit.applied,'不足两个正权重点不能执行WLS。');
smallCfg.mList = 1;
zeroAmplitude = wdr_lo_estimate(smallX,smallT,smallT,smallRidge, ...
    zeros(3,1),smallCfg,[1;2]);
assert(zeroAmplitude.loFitCount==0 && zeroAmplitude.additionalScoreCount==0 && ...
    abs(zeroAmplitude.score-3)<1e-12,'零幅度退化应保留原候选。');
checks.degenerateFallback = true;

%% 8. 式(1)：复噪声总功率及两个实分量各占一半，允许有限样本波动。
totalSnrDb = -5;
expectedPower = cfg.amplitude^2*10^(-totalSnrDb/10);
noise = zeros(cfg.nSamples,64);
for k = 1:64
    signal = wdr_generate_lfm(cfg,totalSnrDb+10*log10(2),[220 -70]);
    noise(:,k) = signal.noise;
end
assert(abs(2*signal.sigma^2-expectedPower)<1e-12*expectedPower && ...
    abs(mean(abs(noise(:)).^2)/expectedPower-1)<0.05 && ...
    abs(mean(real(noise(:)).^2)/(expectedPower/2)-1)<0.05 && ...
    abs(mean(imag(noise(:)).^2)/(expectedPower/2)-1)<0.05, ...
    '复噪声总功率SNR或实部、虚部方差换算错误。');
checks.complexNoisePower = true;
checks.passed = true;
fprintf('师兄算法数值检查：WD、坐标、无噪声峰点、WLS、J、图1分支、退化和噪声共8组通过。\n');
end
