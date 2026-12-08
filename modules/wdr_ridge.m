function [omegaHat,amplitude,index] = wdr_ridge(wd,omegaGrid)
% 取峰模块：逐列选取abs(WD)最大的频率位置。
% 并列最大值由MATLAB选择最先出现的位置；保持此规则不作边界纠正。
omegaGrid = omegaGrid(:).';
assert(size(wd,1)==numel(omegaGrid),'WD的频率维与频率网格不一致。');
[amplitude,index] = max(abs(wd),[],1);
omegaHat = omegaGrid(index);
end
