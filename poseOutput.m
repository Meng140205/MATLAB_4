function [y,physical] = poseOutput(T,twist,Ranchor)
%% 由杆位姿和几何速度构造输出
R=T(1:3,1:3);
pitch=atan2(-R(3,1),hypot(R(1,1),R(2,1)));  % 由旋转矩阵取 ZYX 欧拉角，向量存放顺序为 roll、pitch、yaw。
roll=atan2(R(3,2),R(3,3));
yaw=atan2(R(2,1),R(1,1));
E=[cos(yaw)*cos(pitch), -sin(yaw), 0; ...
   sin(yaw)*cos(pitch),  cos(yaw), 0; -sin(pitch),0,1];  % E 把三个欧拉角导数映射到世界系角速度，故 E\omega 可还原跟踪代价所需的姿态坐标导数。
if abs(cos(pitch))<1e-5, error('V3:Chart','Singular ZYX chart.'); end
y=[T(1:3,4);roll;pitch;yaw;twist(1:3);E\twist(4:6)];  % 式（20）：y 对应 [x_o; dot(x_o)]；physical 中的旋转向量相对本拍锚定姿态，速度保持世界系物理量。
physical=[T(1:3,4);dualarm.rotLog(R*Ranchor');twist];
end
