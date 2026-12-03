function [selected,cutoff] = wdr_sp_select(counts,keepCount)
% 取前L名及截止处所有同分模型；输出按原候选编号排列，保留J同分规则。
counts = counts(:);
validateattributes(keepCount,{'numeric'},{'scalar','integer','positive'});
assert(~isempty(counts) && all(isfinite(counts)),'一致点数量无效。');
ranked = sort(counts,'descend');
cutoff = ranked(min(keepCount,numel(counts)));
selected = find(counts>=cutoff).';
end
