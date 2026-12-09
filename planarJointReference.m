function [pp,dpp]=planarJointReference(arms,q0,path)
%输入机械臂结构体arms、初始关节角q0、参考轨迹结构体path，输出关节参考轨迹及其导数
%% 采样平面路径并初始化两侧末端。这个函数是在根据参考轨迹，求解逆运动学
samples=61;  % 在曲线参数上等距取 61 点，求各点的双臂关节构型。第三版用此参考评价关节偏差，第二版对照还用它生成跟踪参考。
grid=linspace(0,path.phaseEnd,samples);
jointPath=zeros(12,numel(grid));
q=q0;
tips=cell(1,2);%tips是末端位姿存储变量
for i=1:2
    sel=(6*i-5):(6*i);
    [tips{i},~]=dualarm.armGeometry(arms{i},q(sel));
end
maxPositionError=0;maxRotationError=0;minimumSigma=Inf;
options=optimoptions('lsqnonlin','Display','off',...
    'MaxFunctionEvaluations',80,'FunctionTolerance',1e-11,...
    'StepTolerance',1e-11,'OptimalityTolerance',1e-11);%逆运动学求解器
%% 沿连续构型分支求解双臂逆运动学
for sample=1:numel(grid)
    for i=1:2
        sel=(6*i-5):(6*i);
        target=tips{i};  % 让两抓取端相对初始位置产生相同的平面平移，保留各自的初始高度和姿态。target是末端目标位姿
        phase=grid(sample);
        target(1:2,4)=target(1:2,4)+[0.1*sin(phase)+0.2*phase;cos(0.3*phase)-1];
        fun=@(qi) poseResidual(arms{i},qi,target);
        [answer,~,~,flag]=lsqnonlin(fun,q(sel),...
            arms{i}.lower+.01,arms{i}.upper-.01,options);  % 以上一路径点的关节解为初值，并留出 0.01 rad 的限位余量，以沿同一逆运动学分支求解。
        residual=fun(answer);%上面这一句是在求解逆运动学，方法求最值问题，选择Residual最小的q_i。下面都是在检查
        ep=norm(residual(1:3));
        er=norm(residual(4:6))/.2;
        if flag<=0 || ep>1e-5 || er>1e-4
            error('IK path failed at fraction %.3f, arm %d',grid(sample),i);
        end
        q(sel)=answer;%更新当前关节角
        [~,J]=dualarm.armGeometry(arms{i},answer);%计算Jacobi矩阵
        J(4:6,:)=.2*J(4:6,:);  % 用 0.2 缩放转动行后检查最小奇异值，筛除靠近奇异位形的路径。
        minimumSigma=min(minimumSigma,min(svd(J)));
        maxPositionError=max(maxPositionError,ep);
        maxRotationError=max(maxRotationError,er);
    end
    jointPath(:,sample)=q;
end
%% 构造参数样条并检查参考速度
if minimumSigma<.005
    error('Planar:Singular','IK path approaches a singular configuration.');
end
pp=pchip(grid,jointPath);  % pp 是 q(phase)，dpp 是其参数导数。用链式法则取得真正的关节速度后，在多个时刻检查速度上限。
[br,co,~,ord,dim]=unmkpp(pp);
dpp=mkpp(br,co(:,1:end-1).*(ord-1:-1:1),dim);
for t=linspace(0,path.duration,121)
    [~,vd,phase]=dualarm.planarPose(path,t);
    dq=ppval(dpp,phase)*(vd(1)/(0.1*cos(phase)+0.2));
    if max(abs(dq))>.2 || max(abs(vd(1:3)))>.05
        error('Planar:ReferenceSpeed','Reference exceeds the MPC speed bounds.');
    end
end
end

%% 局部函数：抓取端位姿残差
function residual=poseResidual(arm,q,target)
[actual,~]=dualarm.armGeometry(arm,q);
residual=[actual(1:3,4)-target(1:3,4);...
    .2*dualarm.rotLog(actual(1:3,1:3)*target(1:3,1:3).')];
end
