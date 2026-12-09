function model=localModel(arms,q,dq,rod,rodVelocity,grasp,payload)
%% 两臂动力学与无杆分支
q=q(:);dq=dq(:);  % 全阶仿真对象和第二版基线使用此函数。它分别保留两臂与杆的自由度，在同一约束系统内求加速度和抓取反力。
if numel(q)~=12 || numel(dq)~=12
    error('Expected 12 arm positions and velocities');
end
data=cell(1,2);
for i=1:2
    sel=(6*i-5):(6*i);
    [m,h,j,t]=dualarm.armEvaluate(arms{i},q(sel),dq(sel));
    data{i}=struct('M',m,'h',h,'J',j,'tip',t);
end
M=dualarm.blockDiagonal(data{1}.M,data{2}.M);
h=[data{1}.h;data{2}.h];
if isempty(rod)
    B=eye(12);
    model=struct('F',M\B,'g',M\(-h),'velocity',dq,...
        'Aclosure',[],'error',[],'L',[],'l',[]);
    return
end
if nargin<7 || isempty(grasp) || isempty(payload)
    error('Rod model requires grasp transforms and payload');
end
%% 加入杆的惯量与刚性抓取约束
rodVelocity=rodVelocity(:);
if numel(rodVelocity)~=6,error('Expected six-dimensional rod twist');end
Iw=rod(1:3,1:3)*payload.inertia*rod(1:3,1:3).';  % 式（6）至（8）：两臂的惯量和杆惯量各自装入质量块。末端反力按物体作用于机械臂的方向取正。
Mo=dualarm.blockDiagonal(payload.mass*eye(3),Iw);
omega=rodVelocity(4:6);
ho=[0;0;payload.mass*9.81;cross(omega,Iw*omega)];
M=dualarm.blockDiagonal(M,Mo);h=[h;ho];
A=zeros(12,18);e=zeros(12,1);AdotV=zeros(12,1);
graspMap=cell(1,2);objectJacobian=cell(1,2);
for i=1:2
    rows=(6*i-5):(6*i);cols=rows;
    expected=rod*grasp{i};tip=data{i}.tip;
    r=expected(1:3,4)-rod(1:3,4);
    G=[eye(3) -dualarm.skew(r);zeros(3) eye(3)];  % G 把质心速度换算到抓取端，J*dq-G*V=0。A 的两组六行分别表示左、右侧刚性速度约束。
    graspMap{i}=G;
    objectJacobian{i}=G\data{i}.J;
    A(rows,cols)=data{i}.J;
    A(rows,13:18)=-G;
    e(rows)=[tip(1:3,4)-expected(1:3,4);...
        dualarm.rotLog(tip(1:3,1:3)*expected(1:3,1:3).')];
    qi=q(cols);vi=dq(cols);epsilon=1e-4;  % 沿当前 dq 作中心差分，计算 dot(J)*dq；杆上抓取点随杆转动，还要计入 dot(G)*V。
    [~,Jp]=dualarm.armGeometry(arms{i},qi+epsilon*vi);
    [~,Jm]=dualarm.armGeometry(arms{i},qi-epsilon*vi);
    Gdot=zeros(6);Gdot(1:3,4:6)=-dualarm.skew(cross(omega,r));
    AdotV(rows)=((Jp-Jm)/(2*epsilon))*vi-Gdot*rodVelocity;
end
%% 求解全阶约束动力学
v=[dq;rodVelocity];%前4行在建立KKT方程，系数矩阵A、y
rhs=-AdotV;  % 对刚性速度约束 A*v=0 求导，得到加速度约束右端 -dot(A)*v
B=[eye(12);zeros(6,12)];
system=[M -A.';A zeros(12)];%这是KKT对应矩阵，用来求解末端接触力
if cond(system)>1e12,error('Ill-conditioned closed-chain model');end%检查是否病态
solution=system\[[B;zeros(12,12)] [-h;rhs]]; %这里实在求解KKT % 前18 行给两臂与杆的加速度，后 12 行给两侧反力。F*u+g、L*u+l 分别恢复对应的物理量。
model=struct('F',solution(1:18,1:12),'g',solution(1:18,13),...
    'velocity',v,'Aclosure',A,'error',e,...
    'L',solution(19:30,1:12),'l',solution(19:30,13),...
    'Jphi',{objectJacobian},'graspMap',{graspMap});
%% 从抓取反力恢复质心处内力（式 8 至 10）
model.loadShare=[.5;.5];  % 式（8）至（10）：分布载荷矩阵
model.internalF=zeros(12,12);model.internalG=zeros(12,1);%初始化两个矩阵
objectF=Mo*model.F(13:18,:);
objectG=Mo*model.g(13:18)+ho;%计算物体动力学(公式等号左边的3项)，科氏力和重力合并为h_o
for i=1:2
    rows=(6*i-5):(6*i);
    model.internalF(rows,:)=graspMap{i}.'*model.L(rows,:)+...
        model.loadShare(i)*objectF;
    model.internalG(rows)=graspMap{i}.'*model.l(rows)+...
        model.loadShare(i)*objectG;
end
model.velocityClosure=A*v;
end

