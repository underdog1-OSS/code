function wdr_dpcp_save(result)
% 保存本次运行的MAT检查点；数据目录由比较入口准备，不创建图片。
if ~result.cfg.saveResults, return; end
target = result.cfg.resultFile;
assert(~isempty(target) && isfolder(fileparts(target)), ...
    'MAT文件目录不存在，请检查cfg.matDir或cfg.resultFile。');
save(target,'result','-v7.3');
end
