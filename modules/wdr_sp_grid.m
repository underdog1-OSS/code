function grid = wdr_sp_grid(time,ridge,cfg)
% 预处理：时间分组、频率分格，保存非空格及其峰点索引。
time = time(:); ridge = ridge(:);
assert(numel(time)==numel(ridge) && all(diff(time)>0), ...
    '峰点时间必须严格递增且与频率一一对应。');
validateattributes(cfg.sp.timeCells,{'numeric'},{'scalar','integer','positive'});
validateattributes(cfg.sp.frequencyGroupSize,{'numeric'}, ...
    {'scalar','integer','positive'});
omega = cfg.omegaGrid(:).'; step = omega(2)-omega(1);
assert(step>0 && max(abs(diff(omega)-step))<1e-10*max(1,step), ...
    '空间预筛要求等间隔、递增的WD频率采样位置。');
cuts = cfg.sp.frequencyGroupSize:cfg.sp.frequencyGroupSize:numel(omega)-1;
edges = [omega(1)-step/2,omega(cuts)+step/2,omega(end)+step/2];
frequencyBin = discretize(ridge,edges);
assert(all(isfinite(frequencyBin)),'峰点频率超出空间索引覆盖范围。');
n = numel(time); nCells = min(cfg.sp.timeCells,n);
timeBin = floor((0:n-1)*nCells/n)+1;
parts = cell(nCells,1);
for j = 1:nCells
    ids = find(timeBin==j).';
    [occupied,~,pointCell] = unique(frequencyBin(ids));
    part.pointIndices = ids;
    part.timeLeft = time(ids(1)); part.timeRight = time(ids(end));
    part.frequencyLower = reshape(edges(occupied),1,[]);
    part.frequencyUpper = reshape(edges(occupied+1),1,[]);
    part.pointCell = reshape(pointCell,1,[]);
    parts{j} = part;
end
grid.time = time; grid.ridge = ridge; grid.parts = parts;
grid.frequencyEdges = edges;
grid.nPoints = n; grid.nTimeCells = nCells;
grid.nFrequencyCells = numel(edges)-1;
end
