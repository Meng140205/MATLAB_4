function [payload,plate0,q0,grasp,tipToPlate]=squarePlateSetup(arms,mass)%已查
%% 水平方板、相对夹爪与刚性抓取几何（长度 m，角度 rad）
side=0.30; thickness=0.01;%物体的基本参数
payload.mass=mass;
payload.size=[side side thickness];
payload.inertia=mass/12*diag([side^2+thickness^2,side^2+thickness^2,2*side^2]);%长方形的转动惯量公式
yaw=0; % 方板底面平行于地面，板边平行世界 x、y 轴，两爪沿 x 轴相向。
plate0=[cos(yaw) -sin(yaw) 0 0; sin(yaw) cos(yaw) 0 0; 0 0 1 .45; 0 0 0 1];%物体初始位姿，四维矩阵
% 默认路径起点的两组 IK 解；每次启动用 FK 核验夹点位置和夹爪方向。
q0=[3.43558665637;-1.66329421188;-1.89260295343;0.41430723744;-1.86480869559;3.14159537932; ...
    0.29399400278;-1.66329421188;-1.89260295343;0.41430723744;-1.86480869559;3.14159537932];%机械臂初始关节角
% 动力学末端位于掌部原点。理想夹点 TCP 在掌部局部 +z 方向 110 mm。
palmToTCP=eye(4); palmToTCP(3,4)=.110;%设置理想抓取点位于z 轴正方向0.11m处
grasp=cell(1,2); tipToPlate=cell(1,2);
for i=1:2%注：plateToTCP抓取点到物体，grasp{i}EE到物体，palmToTCP抓取点到EE
    inward=[3-2*i;0;0];              % 板坐标系内，左爪朝 +x，右爪朝 -x。左[1;0;0] 右[-1;0;0]
    closing=[0;0;1];                 % 夹指沿板厚方向开合
    edgePoint=-side/2*inward;        % 两条对边的中点，位于厚度中面
    plateToTCP=[cross(closing,inward),closing,inward,edgePoint;0 0 0 1];%物体坐标系到抓取点坐标系的变换矩阵
    grasp{i}=plateToTCP/palmToTCP;   % T_plate,palm 供原模型在掌部计算闭链动力学
    tipToPlate{i}=inv(grasp{i});%因为我们假设刚性夹持，所以这个矩阵在后续搬运过程中保持不变
    palm=dualarm.armGeometry(arms{i},q0(6*i-5:6*i));%下面都是在检查，可忽略
    actual=palm*palmToTCP; target=plate0*plateToTCP;
    posErr=norm(actual(1:3,4)-target(1:3,4));
    angErr=norm(dualarm.rotLog(actual(1:3,1:3)*target(1:3,1:3).'));
    assert(posErr<1e-7 && angErr<1e-7,'Plate:InitialGrasp', ...
        'Arm %d initial TCP mismatch: %.3g m, %.3g rad.',i,posErr,angErr);
end
end
