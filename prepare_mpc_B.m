function [bankFile,meta]=prepare_mpc_B(nominalFile,bankFile)
% 一次性生成方案 B 的时变线性模型。名义输入为已跑完的 3.2 闭环日志。
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(nominalFile)
    nominalFile=fullfile(fileparts(root),'Transport3','3.2[MPC修改]','results','planar_anchored','v3','planar_tracking.mat');
end
if nargin<2 || isempty(bankFile), bankFile=fullfile(root,'model_data','mpc_B.mat'); end
assert(isfile(nominalFile),'找不到名义记录，请指定原版闭环生成的 MAT 文件。');
assert(~strcmpi(char(java.io.File(nominalFile).getCanonicalPath()),char(java.io.File(bankFile).getCanonicalPath())), ...
    '模型表和名义记录必须是不同文件。');
s=load(nominalFile,'log','report','q0');
assert(isfield(s,'report') && s.report.completed,'名义实验须完整结束。');
L=s.log;
% 名义轨迹来自纯 MATLAB 仿真，状态和实际施加的力矩按行存放。
t=L.time(:)'; X=L.X'; U=L.torque'; refXYZ=L.refXYZ';
mass=s.report.plateMass_kg; refMode=s.report.referenceMode;
c.dt=.02; c.N=5; c.iq=[1:6 13:18]; c.iv=[7:12 19:24];
steps=size(U,2);
assert(steps>=1 && isequal(size(U),[12 steps]) && isequal(size(X),[24 steps+1]) && ...
    isequal(size(refXYZ),[3 steps+1]) && numel(t)==steps+1 && ...
    all(isfinite([X(:);U(:);refXYZ(:);t(:)])) && max(abs(t-(0:steps)*c.dt))<1e-7, ...
    '名义日志维数、时间轴或数值异常。');
urdf=fullfile(root,'model_data','dualarm_effort.urdf');
c.arms={dualarm.loadArm(urdf,'left',[.0215 .0215]),dualarm.loadArm(urdf,'right',[.0215 .0215])};
[c.payload,T0,q0,c.grasp,c.tipToRod]=dualarm.squarePlateSetup(c.arms,mass);
assert(norm(q0-s.q0(:),inf)<1e-6 && norm(q0-X(c.iq,1),inf)<1e-6 && norm(X(c.iv,1),inf)<1e-6, ...
    '名义记录与当前方板构型或初速不匹配。');
path=struct('mode',refMode,'rod0',T0,'duration',60,'phaseEnd',1);
for j=1:steps+1
    T=dualarm.planarPose(path,t(j));
    assert(norm(T(1:3,4)-refXYZ(:,j))<1e-7,'名义记录与当前参考路径不匹配。');
end
meta=dualarm.bankSignature(c,T0,q0,path);
meta.steps=steps; meta.source=char(nominalFile);
% 最后一拍仍需包含完整预测窗口。记录末尾以最后的力矩作欧拉外推。
timer=tic;
for j=1:steps+c.N
    if j<=steps+1, x=X(:,j); else, x=node(j-1).fd; end
    u=U(:,min(j,steps));
    [~,plate]=dualarm.jointOutput(c,x,eye(3));
    R=plate(1:3,1:3);
    [fd,A,B,y,C]=dualarm.linearStage(c,x,u,R);
    entry=struct('x',x,'u',u,'fd',fd,'A',A,'B',B,'rot',R,'y',y,'C',C);
    if j==1, node=repmat(entry,1,steps+c.N); end
    node(j)=entry;
    if mod(j,100)==0, fprintf('建表进度 %d/%d\n',j,steps+c.N); end
end
meta.buildSeconds=toc(timer);
% 在同一目录先写完临时文件，再替换模型表，避免留下半份模型。
[folder,~,~]=fileparts(bankFile);
if isempty(folder), folder=pwd; end
if ~isfolder(folder), mkdir(folder); end
tmp=[tempname(folder) '.mat'];
guard=onCleanup(@()discardTemporary(tmp));
save(tmp,'meta','node','-v7');
[ok,msg]=movefile(tmp,bankFile,'f'); assert(ok,'%s',msg);
fprintf('方案 B 已生成：%d 个节点，覆盖 %.2f s 控制窗口；离线建模 %.2f s。\n%s\n',numel(node),steps*c.dt,meta.buildSeconds,bankFile);
end

function discardTemporary(file)
if isfile(file), delete(file); end
end
