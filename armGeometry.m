function [tip,J,M,g] = armGeometry(arm,q)%已查
%% 沿关节链求末端位姿与雅可比
q = q(:);
validateattributes(q,{'double'},{'finite','real','numel',6});
tip = getTransform(arm.tree,q,arm.tip);  % world 系下的掌部位姿
if nargout >= 2
    Jtool = geometricJacobian(arm.tree,q,arm.tip);
    J = Jtool([4:6 1:3],:);  % 第三版为 [线速度; 角速度]，工具箱为 [角速度; 线速度]
end
%% 连杆及夹指的惯量与重力
if nargout >= 3
    M = massMatrix(arm.tree,q);
end
if nargout >= 4
    g = gravityTorque(arm.tree,q);  % 静止时抵消重力所需的关节力矩
end
end
