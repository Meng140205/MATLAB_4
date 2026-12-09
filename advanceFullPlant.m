function [next,rod,twist,checks]=advanceFullPlant(c,X,rod,twist,u)
%% 给定首步力矩，独立推进全阶仿真对象
model=dualarm.localModel(c.arms,X(c.iq),X(c.iv),rod,twist,c.grasp,c.payload);  %调用了loacalmodel函数% 仿真对象接收求解器的首步力矩 u，由全阶动力学独立计算实际加速度，随后得到下一拍的 X、杆位姿和速度。
a=model.F*u+model.g; dt=c.dt;
q=X(c.iq)+dt*X(c.iv)+0.5*dt^2*a(1:12);  % a(1:12) 为两臂关节加速度，a(13:15) 为杆质心线加速度，a(16:18) 为世界系角加速度。
dq=X(c.iv)+dt*a(1:12);
rod(1:3,4)=rod(1:3,4)+dt*twist(1:3)+0.5*dt^2*a(13:15);
angle=dt*twist(4:6)+0.5*dt^2*a(16:18); theta=norm(angle);
K=dualarm.skew(angle);
if theta<1e-8  % 由本步转角构造增量旋转矩阵。小角度用二阶近似；世界系表达的旋转增量从左侧乘到原姿态上。
    dR=eye(3)+K+0.5*K*K;
else
    dR=eye(3)+sin(theta)/theta*K+((1-cos(theta))/theta^2)*K*K;
end
rod(1:3,1:3)=dR*rod(1:3,1:3);
twist=twist+dt*a(13:18);
%% 抓取投影及其前后残差
raw=X; raw(c.iq)=q; raw(c.iv)=dq;
checks.pre=dualarm.closureMetric(c,raw);  % 分别在投影前后测闭链残差。这里固定已积分的杆状态来校正两臂，预测器按式（18）直接推进，保留其闭链残差。
[qp,vp]=dualarm.rigidProject(c.arms,q,rod,twist,c.grasp);
next=X; next(c.iq)=qp; next(c.iv)=vp;
checks.post=dualarm.closureMetric(c,next);
checks.correction=[norm(qp-q,inf);norm(vp-dq,inf)];
checks.acceleration=a(1:12);
checks.internal=model.internalF*u+model.internalG;%内力值，调用了变量model来自localModel函数
end
