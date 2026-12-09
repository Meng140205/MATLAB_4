function [out,C]=bankOutput(node,X,Ranchor)
% 原表中的局部旋转约束锚在该节点的名义姿态；在线换到本拍实测姿态。
C=node.C; out=node.y;
phi=dualarm.rotLog(node.rot*Ranchor'); theta=norm(phi); W=dualarm.skew(phi);
if theta<1e-4
    coeff=1/12+theta^2/720;
else
    coeff=(1-.5*theta*cot(theta/2))/theta^2;
end
C(16:18,:)=(eye(3)-.5*W+coeff*W*W)*C(16:18,:);
out(16:18)=phi;
out=out+C*(X-node.x);
end
