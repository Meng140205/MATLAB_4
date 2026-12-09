function residual=closureMetric(c,X)
%% 比较左右臂恢复的物体位姿和速度
[T1,J1]=dualarm.objectKinematics(c.arms{1},X(1:6),c.tipToRod{1});  % 从两侧独立重建物体状态，比较两侧对同一刚体运动的估计。
[T2,J2]=dualarm.objectKinematics(c.arms{2},X(13:18),c.tipToRod{2});
gap=T1(1:3,4)-T2(1:3,4);
angle=dualarm.rotLog(T1(1:3,1:3)*T2(1:3,1:3)');
v=J1*X(7:12)-J2*X(19:24);
residual=[norm(gap);norm(angle);norm(v(1:3));norm(v(4:6))];  % 依次输出位置差（m）、姿态差（rad）、线速度差（m/s）、角速度差（rad/s）的二范数。
end
