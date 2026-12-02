function signal = wdr_generate_lfm(cfg,snrDb,parameters)
% 信号模块：矩形均匀抽样与越界拒绝产生a、b，再调用awgn加噪。
% 可选parameters=[a b]仅用于检查或已知参数输入；正式实验不传此参数。
if nargin<3 || isempty(parameters)
    while true
        a = (2*rand-1)*2*cfg.omegaLimit;
        b = (2*rand-1)*cfg.omegaLimit;
        if abs(b-0.5*a)<=cfg.omegaLimit && abs(b+0.5*a)<=cfg.omegaLimit
            break;
        end
    end
else
    validateattributes(parameters,{'numeric'},{'real','finite','numel',2});
    a = parameters(1); b = parameters(2);
    assert(max(abs([b-0.5*a b+0.5*a]))<=cfg.omegaLimit+1e-10, ...
        '真实频率超出配置规定的边界。');
end
phaseClean = 0.5*a*cfg.t.^2+b*cfg.t;
xClean = exp(1j*phaseClean);
% 保留行向量形状和原awgn调用，避免改变加噪实现或随机数消耗顺序。
xNoisy = awgn(xClean,snrDb,'measured');
signal.a = a; signal.b = b;
signal.t = cfg.t;
signal.clean = xClean; signal.x = xNoisy;
signal.noise = xNoisy-xClean;
signal.omegaTrue = a*cfg.tWd+b;
signal.snrDb = snrDb;
end
