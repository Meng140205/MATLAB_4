function [next,F] = eulerStep(c,X,u)
%% 式（16）至（18）：两臂加速度由同一个闭链方程求出
[F,b]=dualarm.jointDynamics(c,X);
next=X;
next(c.iq)=X(c.iq)+c.dt*X(c.iv);       % 用本拍速度更新关节位置
next(c.iv)=X(c.iv)+c.dt*(F*u+b);       % 当拍力矩先作用于下一节点速度
end
