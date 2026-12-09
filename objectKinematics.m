function [rod,Jphi] = objectKinematics(arm,q,tipToRod)
%% 由单侧抓取端恢复杆质心运动
[tip,J] = dualarm.armGeometry(arm,q);  % 式（15）、（20）的运动学：根据一侧臂的关节角求末端位姿，再用固定抓持关系恢复杆质心位姿。
rod = tip*tipToRod;
lever = tip(1:3,4)-rod(1:3,4);
Jphi = [J(1:3,:)+dualarm.skew(lever)*J(4:6,:); J(4:6,:)];  % 两点的角速度相同；将末端线速度换算到质心，得到以世界系几何速度表示的 Jphi。
end
