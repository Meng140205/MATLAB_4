function S=skew(v)
%% 三维叉积的反对称矩阵
v=v(:);  % 将三维向量 v 写成反对称矩阵 S，使 S*w 等于 v 与 w 的叉积。杆质心与抓取点的速度换算会用到它。
if numel(v)~=3,error('Expected three-vector');end
S=[0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0];
end
