function [rod,twist,phase] = planarPose(path,time)%已查
%% 平面参考位置与解析速度
rod=path.rod0;  % 物体初始位姿赋值给rod
if strcmp(path.mode,'world')
    phase=time; phaseRate=1;  % world 模式直接以物理时间为曲线参数
    origin=[0;0];
else % 式（24）、（25）：anchored 模式按物理时间线性推进
    %s=min(1,max(0,time/path.duration));  % 截断归一化时间；运动结束后停在终点。将s限制在0-1
    %phase=path.phaseEnd*(10*s^3-15*s^4+6*s^5);  % 【轨迹参数只用t？】anchored 模式以五次多项式平滑推进曲线参数
    %phaseRate=(path.phaseEnd/path.duration)*30*s^2*(1-s)^2;
    t = min(max(time,0),path.duration);             % 运动结束后停在终点
phase = (path.phaseEnd / path.duration) * t;
phaseRate = (path.phaseEnd / path.duration) * ...
            double(time >= 0 && time < path.duration);
    origin=path.rod0(1:2,4)-[0;1];  % 减去 [0;1] 再加初始平面坐标，使参考起点与抓持点重合
end
rod(1:2,4)=origin+[0.1*sin(phase)+0.2*phase;cos(0.3*phase)];%【参考轨迹】参考轨迹的x y分量，因为当前参考轨迹z方向不变
twist=[(0.1*cos(phase)+0.2)*phaseRate;-0.3*sin(0.3*phase)*phaseRate;zeros(4,1)];%【参考速度】 对曲线按时间求导；竖直速度及角速度均为零
end
%输入：轨迹结构体path，当前仿真时间
%输出的三个值：rod是物体参考轨迹x y分量，twist是参考轨迹对t求导的结果(参考速度)，phase是参考轨迹参数
