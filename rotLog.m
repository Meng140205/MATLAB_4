function v=rotLog(R)%已查
%% 由相对旋转矩阵求轴角误差
if ~isequal(size(R),[3 3]),error('Expected 3x3 rotation');end
c=max(-1,min(1,(trace(R)-1)/2));  % 从相对旋转矩阵求旋转向量：方向是旋转轴，模长是旋转角（rad），用于姿态误差及闭链残差。
theta=acos(c);
vee=[R(3,2)-R(2,3);R(1,3)-R(3,1);R(2,1)-R(1,2)];
if theta<1e-7  % 接近零角时作小角近似；接近 π 时从 R+I 提取旋转轴，以避免除以很小的 sin(theta)。
    v=vee/2;
elseif abs(pi-theta)<1e-5
    [U,~,~]=svd(R+eye(3));
    axis=U(:,1);axis=axis/norm(axis);
    if dot(axis,vee)<0,axis=-axis;end
    v=theta*axis;
else
    v=theta/(2*sin(theta))*vee;%旋转矩阵对应的向量，推导的公式
end
end%这个函数是在计算姿态误差，在另一个函数squarePlateSetup的检查部分使用到
