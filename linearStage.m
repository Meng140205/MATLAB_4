function [next,A,B,out,C] = linearStage(c,X,u,Ranchor)
%% 名义状态的一步预测（式 18）与关节力矩输入矩阵（式 19）
[next,F]=dualarm.eulerStep(c,X,u);
A=eye(24); A(c.iq,c.iv)=c.dt*eye(12);
B=zeros(24,12); B(c.iv,:)=c.dt*F;  % 给定 X 时加速度对 u 的导数就是 F
%% 对状态和输出求导（式 19、21）
% 仅速度行含非线性加速度。名义点和扰动点均沿同一未投影的一步映射。
h=1e-6;
for j=1:24  % 逐列扰动 24 维状态，作前向差分
    trial=X; trial(j)=trial(j)+h;
    trialNext=dualarm.eulerStep(c,trial,u);
    A(c.iv,j)=(trialNext(c.iv)-next(c.iv))/h;
end
[out,C]=dualarm.linearOutput(c,X,Ranchor);
% 式（19）的绝对坐标截距为 next-A*X-B*u。QP 用围绕 next 的等价偏差形式。
end
