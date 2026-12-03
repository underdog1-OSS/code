function wdr_sp_save(result)
% 保存数据，不创建图片；正式运行每个SNR后覆盖本次运行的同一个检查点。
if ~result.cfg.saveResults, return; end
folder = fileparts(result.cfg.resultFile);
if ~isfolder(folder), mkdir(folder); end
save(result.cfg.resultFile,'result','-v7.3');
end
