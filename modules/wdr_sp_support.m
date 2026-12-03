function [counts,diagnostics] = wdr_sp_support(a,b,grid,epsilon,blockSize)
% 对源时间格的频率像作保守包围，仅对相交格中的峰点计算精确残差。
% 返回值必须与sum(abs(ridge-(a*t+b))<epsilon)逐模型完全相同。
a = a(:); b = b(:); m = numel(a);
assert(numel(b)==m && all(isfinite(a)) && all(isfinite(b)), ...
    '候选直线参数无效。');
validateattributes(epsilon,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(blockSize,{'numeric'},{'scalar','integer','positive'});
counts = zeros(m,1); potentialCounts = zeros(m,1);
for first = 1:blockSize:m
    last = min(first+blockSize-1,m); ids = first:last;
    aa = a(ids); bb = b(ids); nBlock = numel(ids);
    blockCounts = zeros(nBlock,1); blockPotential = zeros(nBlock,1);
    for j = 1:grid.nTimeCells
        part = grid.parts{j};
        left = aa*part.timeLeft+bb; right = aa*part.timeRight+bb;
        low = min(left,right)-epsilon; high = max(left,right)+epsilon;
        % 包围区域微量外扩以避免浮点边界误剔除；最终残差仍严格小于epsilon。
        scale = max(1,max(abs([low;high;part.frequencyLower(:); ...
            part.frequencyUpper(:)])));
        padding = 32*eps(scale);
        intersects = high+padding>=part.frequencyLower & ...
            low-padding<=part.frequencyUpper;
        % 一个格子判断一次，再展开到该格保存的点；不计算被剔除点的残差。
        [modelId,localPoint] = find(intersects(:,part.pointCell));
        if isempty(modelId), continue; end
        pointId = part.pointIndices(localPoint);
        residual = abs(grid.ridge(pointId(:))- ...
            (aa(modelId).*grid.time(pointId(:))+bb(modelId)));
        blockPotential = blockPotential+accumarray(modelId,1,[nBlock 1]);
        blockCounts = blockCounts+accumarray(modelId, ...
            double(residual<epsilon),[nBlock 1]);
    end
    counts(ids) = blockCounts;
    potentialCounts(ids) = blockPotential;
end
diagnostics.potentialCounts = potentialCounts;
diagnostics.testedResiduals = sum(potentialCounts);
diagnostics.fullResiduals = m*grid.nPoints;
diagnostics.testedFraction = diagnostics.testedResiduals/diagnostics.fullResiduals;
end
