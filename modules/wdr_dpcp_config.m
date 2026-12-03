function cfg = wdr_dpcp_config
% DPCP局部优化配置；共享原WD-RANSAC的信号、网格、抽样与MSE口径。
cfg = wdr_config;
cfg.version = 'WD-RANSAC与DPCP局部优化对比';
cfg.dpcp.enabled = true;
cfg.dpcp.inlierBins = 3;                 % 频率残差门限=3个实际WD网格间隔。
cfg.dpcp.minInliers = 3;
cfg.dpcp.maxLocalAttempts = 20;          % 无效一致集也消耗一次尝试，保证预算有界。
cfg.dpcp.maxIterations = 50;
cfg.dpcp.initialStep = 0.1;              % 平均绝对投影目标的初始步长。
cfg.dpcp.backtrackFactor = 0.5;
cfg.dpcp.maxBacktracks = 12;            % 每次迭代最多尝试12个步长。
cfg.dpcp.relativeTolerance = 1e-6;
cfg.dpcp.absoluteTolerance = 1e-12;
cfg.dpcp.minAbsQ = 1e-8;                % 拒绝无法稳定恢复omega(t)的近竖直模型。
cfg.warmup = true;
cfg.saveResults = true;
cfg.saveFigure = true;
cfg.outputDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'result');
cfg.matDir = fullfile(cfg.outputDir,'WD_DPCP_RANSAC','MAT');
cfg.resultFile = '';                    % 自动命名MAT文件，保存到cfg.matDir。
cfg.figureFile = '';                    % 留空使用含M与试验次数的固定PNG文件名。
cfg.notes = [cfg.notes; { ...
    '只在原候选J刷新历史最优时尝试局部优化，先保存原候选，再决定是否接受重估。'; ...
    '固定本次一致集，以当前两点线初始化等权DPCP；不叠加WLS或WD幅度权重。'; ...
    'DPCP内层只评价平均绝对投影目标；结束后最多额外计算一次全样本J。'; ...
    '局部尝试、迭代和回溯均有上限；达到预算后继续完成原RANSAC抽样。'; ...
    '两种方法独立运行完整管线，使用相同信号、点对和连续随机流，交替计时顺序。'; ...
    '仅显示一个figure，左右两个子图分别为最终MSE和平均完整运行时间。'; ...
    '最终PNG大图保存在result，MAT检查点保存在result/WD_DPCP_RANSAC/MAT。'; ...
    'PNG默认以M和试验次数命名，再次运行会更新同名图片。'}];
end
