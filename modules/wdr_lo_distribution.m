function [wd,omega,time] = wdr_lo_distribution(x,cfg)
% 师兄稿件式(3)及表1：对延迟-L/2,...,L/2-1直接作有限求和。
% 输出的每行对应角频率，每列对应中心时刻；当前尺寸为256×256。
% 保留该有限延迟集合产生的复数结果，后续按式(4)(5)对完整结果取abs。
% 本入口不采用旧wdr_distribution中的偶数端点共轭平均或强制取实部。
x = x(:);
L = cfg.wdLength;
assert(numel(x)==cfg.nSamples && mod(L,2)==0, ...
    '信号长度必须与配置一致，延迟长度必须是偶数。');
lag = (-L/2:L/2-1).';
center = cfg.centerIndices(:).';
plus = bsxfun(@plus,lag,center);
minus = bsxfun(@minus,center,lag);
assert(min(plus(:))>=1 && max(plus(:))<=numel(x) && ...
    min(minus(:))>=1 && max(minus(:))<=numel(x), ...
    '论文延迟集合超出当前信号可用范围。');
correlation = x(plus).*conj(x(minus));
wd = fftshift(fft(ifftshift(correlation,1),L,1),1);
omega = (-L/2:L/2-1).'*pi/(L*cfg.dt);
time = cfg.t(cfg.centerIndices);
end
