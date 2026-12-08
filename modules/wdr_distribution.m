function [wd,omega,time] = wdr_distribution(x,cfg)
% WD模块：逐延迟构造相关矩阵，再作原程序中的E_WD*P。
% 行对应频率，列对应中心时刻；输出保留复数，不取实部、不平均端点。
x = x(:).';
assert(numel(x)==cfg.nSamples,'输入信号长度与配置不一致。');
nLag = numel(cfg.lag); nTime = numel(cfg.centerIndices);
assert(isequal(size(cfg.wdKernel),[numel(cfg.omegaGrid) nLag]), ...
    'WD核矩阵维度错误，修改网格或延迟后需要重新生成配置。');
assert(min(cfg.centerIndices)+min(cfg.lag)>=1 && ...
    max(cfg.centerIndices)+max(cfg.lag)<=numel(x) && ...
    min(cfg.centerIndices)-max(cfg.lag)>=1 && ...
    max(cfg.centerIndices)-min(cfg.lag)<=numel(x), ...
    '延迟超出观测信号边界。');
products = zeros(nLag,nTime);
for k = 1:nLag
    lag = cfg.lag(k);
    plus = cfg.centerIndices+lag;
    minus = cfg.centerIndices-lag;
    products(k,:) = x(plus).*conj(x(minus));
end
wd = cfg.wdKernel*products;
omega = cfg.omegaGrid;
time = cfg.tWd;
end
