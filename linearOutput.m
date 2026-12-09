function [out,C]=linearOutput(c,X,Ranchor)
%% 式（20）、（21）：跟踪输出与物理限幅输出共用同一名义点
out=dualarm.jointOutput(c,X,Ranchor);
C=zeros(24,24); h=1e-6;
for col=1:12  % 输出由左臂恢复，右臂力矩通过闭链加速度影响未来节点
    probe=X; probe(col)=probe(col)+h;
    delta=dualarm.jointOutput(c,probe,Ranchor)-out;
    delta(4:6)=atan2(sin(delta(4:6)),cos(delta(4:6))); % 跨越 ±π 时沿邻近分支作差
    C(:,col)=delta/h;  % 同时包含速度输出对关节位置和速度的偏导
end
end
