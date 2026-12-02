function pairs = wdr_sample_pairs(nTime,count,cfg)
% 抽样模块：截断高斯分布抽样，每批生成需求数量3倍的候选编号。
validateattributes(count,{'numeric'},{'scalar','integer','positive'});
validateattributes(nTime,{'numeric'},{'scalar','integer','>=',2});
validateattributes(cfg.gaussianStdIndex,{'numeric'},{'scalar','real','finite','positive'});
first = draw_indices(count,nTime,cfg.gaussianStdIndex);
second = draw_indices(count,nTime,cfg.gaussianStdIndex);
same = first==second;
while any(same)
    second(same) = draw_indices(sum(same),nTime,cfg.gaussianStdIndex);
    same = first==second;
end
swap = first>second;
temporary = first(swap);
first(swap) = second(swap);
second(swap) = temporary;
pairs = [first;second];
end

function index = draw_indices(count,nTime,sigma)
% 越界值直接丢弃，不裁剪到端点；多产生但未使用的随机数也保持与原文一致。
mu = (nTime+1)/2;
index = zeros(1,count); completed = 0;
while completed<count
    need = count-completed;
    candidate = round(mu+sigma*randn(1,3*need));
    candidate = candidate(candidate>=1 & candidate<=nTime);
    take = min(need,numel(candidate));
    if take>0
        index(completed+1:completed+take) = candidate(1:take);
        completed = completed+take;
    end
end
end
