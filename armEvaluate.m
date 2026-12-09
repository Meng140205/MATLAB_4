function [M,h,J,tip] = armEvaluate(arm,q,dq)
%% 提取单臂惯量与偏置（式 6）
q = q(:); dq = dq(:);
validateattributes(dq,{'double'},{'finite','real','numel',6});
[tip,J,M,g] = dualarm.armGeometry(arm,q);
h = velocityProduct(arm.tree,q,dq) + g;  % h = C(q,dq)*dq + G(q)
end
