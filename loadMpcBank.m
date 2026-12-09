function [nodes,meta]=loadMpcBank(file,c,T0,q0,path,steps)
if ~isfile(file), error('Plate32:MissingBank','找不到模型表 %s，请先运行 prepare_mpc_B。',file); end
s=load(file,'meta','node'); meta=s.meta;
expected=dualarm.bankSignature(c,T0,q0,path);
keys=fieldnames(expected);
for i=1:numel(keys)
    k=keys{i};
    if ~isfield(meta,k) || ~isequal(expected.(k),meta.(k))
        error('Plate32:BankMismatch','模型表字段 %s 与本次实验不符，请用匹配的名义日志重新建表。',k);
    end
end
if steps>meta.steps || numel(s.node)~=meta.steps+c.N
    error('Plate32:BankDuration','模型表覆盖 %.2f s，请缩短时长或用更长的名义记录建表。',meta.steps*c.dt);
end
nodes=s.node;
end
