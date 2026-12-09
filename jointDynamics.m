function [F,b,internalMap,staticTorque] = jointDynamics(c,X)
%% 各臂增广惯量与偏置（式 6、7、12）。
Maug=cell(1,2); Jphi=cell(1,2); offset=cell(1,2);  % 第三版预测器在给定 X 时生成 ddq=F*u+b
bias=zeros(12,1); staticTorque=zeros(12,1);
for side=1:2
    rows=(1:6)+6*(side-1);
    stateBase=12*(side-1);
    q=X(stateBase+(1:6)); dq=X(stateBase+(7:12));
    [M,h,J,tip,tipBias] = dualarm.armBias(c.arms{side},q,dq);  % 式（6）：h=C*dq+G；tipBias 为零关节加速度下的末端偏置加速度
    rod=tip*c.tipToRod{side};
    r=tip(1:3,4)-rod(1:3,4);  % r 从杆质心指向抓取端，分量在世界系表达
    shift=[eye(3),dualarm.skew(r);zeros(3),eye(3)];
    Jphi{side}=shift*J;  % Jphi*dq 得到质心线速度和世界系角速度
    twist=Jphi{side}*dq; w=twist(4:6);
    offset{side}=shift*tipBias-[cross(w,cross(w,r));zeros(3,1)];  % 几何坐标下的 dot(Jphi)*dq，包含力臂转动的向心修正
    if side==1
        R=rod(1:3,1:3); Iw=R*c.payload.inertia*R';  % 把杆体质心惯量转到世界系
        Mo=dualarm.blockDiagonal(c.payload.mass*eye(3),Iw);
        weight=[0;0;c.payload.mass*9.81;0;0;0];
        ho=weight+[zeros(3,1);cross(w,Iw*w)];
    end
    Jp=Jphi{side};
    Maug{side}=M+0.5*(Jp'*Mo*Jp);  % 式（10）至（12）：每臂分担一半杆惯量，得到增广惯量
    bias(rows)=h+0.5*Jp'*(Mo*offset{side}+ho);  % 增广偏置包含本臂偏置、杆的运动偏置及重力
    staticTorque(rows)=h+0.5*Jp'*weight;  % 仅在零速初态取此输出作为两臂静态力矩
end
%% 联立闭链动力学并提取力矩映射（式 15、16）
D=[Jphi{1},-Jphi{2}];  % 式（15）：D*ddq=offset2-offset1 保证两臂给出共同的杆加速度
K=[dualarm.blockDiagonal(Maug{:}),-D';D,zeros(6)];  % 式（16）：未知量为 [ddq1;ddq2;fI1]，右臂内力与左臂相反
sol=K\[eye(12),-bias;zeros(6,12),offset{2}-offset{1}];  % 前 12 列是单位力矩对应的响应，最后一列是偏置
F=sol(1:12,1:12); b=sol(1:12,13); internalMap=sol(13:18,:);  % 加速度为 F*u+b；internalMap*[u;1] 恢复质心处的左侧内力旋量
end
