function [M,h,J,tip,tipBias] = armBias(arm,q,dq)
%% 计算零关节加速度下的单臂动力学
q = q(:); dq = dq(:);
[tip,J,M] = dualarm.armGeometry(arm,q);
h = inverseDynamics(arm.tree,q,dq,zeros(6,1));

%% 末端偏置加速度 tipBias = dot(J)*dq，顺序为 [线加速度; 角加速度]
% 六个转动关节串联。v、w 的第 i 列是关节 i 对掌部线、角速度的贡献。
v = J(1:3,:) .* dq.';
w = J(4:6,:) .* dq.';
wBefore = [zeros(3,1), cumsum(w(:,1:end-1),2)];  % 各关节上游的角速度
% 同一关节产生向心项。每对不同关节在线加速度的混合偏导中各出现两次。
linearBias = sum(cross(w + 2*wBefore,v,1),2);
angularBias = sum(cross(wBefore,w,1),2);
tipBias = [linearBias; angularBias];
end
