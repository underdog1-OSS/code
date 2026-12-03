function data = wdr_dpcp_prepare(time,ridge,cfg)
% 缓存全体峰点的尺度与齐次单位向量；不使用信号真值或WD峰值幅度。
time = time(:).'; ridge = ridge(:).';
validateattributes(time,{'numeric'},{'real','finite','vector','nonempty'});
validateattributes(ridge,{'numeric'},{'real','finite','vector','nonempty'});
assert(numel(time)==numel(ridge) && numel(unique(time))==numel(time), ...
    '峰点数量不匹配或时间坐标重复。');
options = cfg.dpcp;
validateattributes(options.inlierBins,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(options.minInliers,{'numeric'},{'scalar','integer','>=',3});
validateattributes(options.maxLocalAttempts,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(options.maxIterations,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(options.maxBacktracks,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(options.initialStep,{'numeric'},{'real','scalar','positive','finite'});
validateattributes(options.backtrackFactor,{'numeric'},{'real','scalar','>',0,'<',1});
validateattributes(options.relativeTolerance,{'numeric'},{'real','scalar','nonnegative','finite'});
validateattributes(options.absoluteTolerance,{'numeric'},{'real','scalar','nonnegative','finite'});
validateattributes(options.minAbsQ,{'numeric'},{'real','scalar','>',0,'<',1});
grid = cfg.omegaGrid(:);
assert(numel(grid)>=2 && all(isfinite(grid)) && all(diff(grid)>0), ...
    '频率网格必须有限且严格递增。');
spacing = diff(grid);
assert(max(abs(spacing-spacing(1)))<=1e-10*max(1,abs(spacing(1))), ...
    '按频率格数设门限需要等间隔网格。');
data.timeScale = max(abs(time)); data.frequencyScale = max(abs(grid));
assert(data.timeScale>0 && data.frequencyScale>0,'时间或频率尺度退化。');
data.time = time; data.ridge = ridge;
data.threshold = options.inlierBins*spacing(1);
raw = [time/data.timeScale; ridge/data.frequencyScale; ones(size(time))];
data.z = raw./sqrt(sum(raw.^2,1));
data.options = options;
end
