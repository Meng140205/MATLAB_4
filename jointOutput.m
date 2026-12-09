function [out,rod] = jointOutput(c,X,Ranchor)
%% 由关节状态构造跟踪输出及约束输出
[rod,Jphi]=dualarm.objectKinematics(c.arms{1},X(1:6),c.tipToRod{1});  % 式（20）：从左臂的 q1 恢复杆位姿，从 dq1 恢复杆的几何速度。闭链中右臂力矩也通过共同动力学影响该输出。
[y,physical]=dualarm.poseOutput(rod,Jphi*X(7:12),Ranchor);
out=[y;physical];  % 前 12 项 y 用来跟踪；后 12 项 physical 用来限幅。尤其要区分欧拉角导数和物理角速度。
end
