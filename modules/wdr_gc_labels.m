function [isInlier, diagnostic] = wdr_gc_labels(signedResidual, tau, beta)
% 单次图割选点：时间相邻的峰点构成若干条链，用二状态动态规划精确求解。
% 这是本对话提出的WD简化适配，不是原论文完整GC-RANSAC的复现。
% 第i个点的有符号频率残差为e_i，z_i=e_i/tau。
% 仅在abs(e_i-e_(i-1))<=2*tau时连边，不访问真值、不遍历整张WD网格。
%
% 标签0=内点、1=外点；单点代价D_i(0)=min(z_i^2,4)，D_i(1)=1。
% 令u_i=min(z_i^2,1)，借鉴GC-RANSAC期刊版式(6)的成对项：
% V(0,0)=0；V(0,1)=V(1,0)=1；V(1,1)=1-(u_i+u_j)/2。
% 最小化 E=sum_i D_i(label_i)+beta*sum_(i,j有边) V(label_i,label_j)。
% beta直接作用于上述代价，不等同于原论文经过整体归一化后的lambda。
%
% 每个位置分别保存“当前点为内/外”时的最优前缀及其前驱；最后回溯。
% 不提前固定任何点的标签；时间和存储复杂度均为O(峰点数)。
validateattributes(signedResidual,{'numeric'},{'real','finite'});
assert(isvector(signedResidual) || isempty(signedResidual), ...
    'wdr:GcResidualShape','峰点残差必须是向量。');
validateattributes(tau,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(beta,{'numeric'},{'scalar','real','finite','nonnegative'});
signedResidual = signedResidual(:);
nPoints = numel(signedResidual);
z = signedResidual/tau;
inlierCost = min(z.^2,4);
u = min(z.^2,1);
edgeFlags = abs(diff(signedResidual))<=2*tau;

diagnostic.tau = tau;
diagnostic.beta = beta;
diagnostic.signedResidual = signedResidual;
diagnostic.normalizedResidual = z;
diagnostic.inlierCost = inlierCost;
diagnostic.edgeFlags = edgeFlags;
diagnostic.edgeCount = nnz(edgeFlags);
if nPoints==0
    isInlier = false(0,1);
    diagnostic.labels = zeros(0,1,'uint8');
    diagnostic.minimumEnergy = 0;
    diagnostic.terminalCosts = [0 0];
    return;
end

% MATLAB状态下标1=内点，2=外点；输出标签再转为0/1。
cost = [inlierCost(1) 1];
predecessor = zeros(nPoints,2,'uint8');
for i = 2:nPoints
    if edgeFlags(i-1)
        differentCost = beta;
        bothOutlierCost = beta*(1-(u(i-1)+u(i))/2);
    else
        % 无连边时当前点与前一个点的标签相互独立。
        differentCost = 0;
        bothOutlierCost = 0;
    end
    % 当前点假设为内：比较“前点内->当前内”和“前点外->当前内”。
    [bestInlier,previousInlier] = min([cost(1),cost(2)+differentCost]);
    % 当前点假设为外：比较“前点内->当前外”和“前点外->当前外”。
    [bestOutlier,previousOutlier] = min( ...
        [cost(1)+differentCost,cost(2)+bothOutlierCost]);
    predecessor(i,:) = uint8([previousInlier previousOutlier]);
    cost = [inlierCost(i)+bestInlier,1+bestOutlier];
end

[minimumEnergy,lastState] = min(cost);
states = zeros(nPoints,1,'uint8');
states(end) = uint8(lastState);
for i = nPoints:-1:2
    states(i-1) = predecessor(i,states(i));
end
isInlier = states==1;
diagnostic.labels = uint8(~isInlier); % 0=内点，1=外点。
diagnostic.minimumEnergy = minimumEnergy;
diagnostic.terminalCosts = cost;
end
