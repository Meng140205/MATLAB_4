function result=solveJointMPC(c,X,Ubar,previousForce,refs,Ranchor,k,internalMap)
%% 决策变量与节点边界（式 14、23）
N=c.N; n=12*N;  % 式（14）、（22）：N 步对应 12N 个变量，du 表示相对于名义力矩的偏移
q0=X(c.iq);
initialOut=dualarm.jointOutput(c,X,Ranchor);
lo=[max(c.lower+.01,q0-.15);-0.2*ones(12,1); ...
    initialOut(13:15)-.03;-.10*ones(3,1);-.05*ones(3,1);-.10*ones(3,1)];  % 式（23）：关节绝对限位与相对本拍起点的局部范围取交集
hi=[min(c.upper-.01,q0+.15);0.2*ones(12,1); ...
    initialOut(13:15)+.03;.10*ones(3,1);.05*ones(3,1);.10*ones(3,1)];
%% 沿名义轨迹消去状态，构造二次代价（式 18、21、22）
box=zeros(36*(N+1),n); centre=zeros(36*(N+1),1);  % 每个节点的 36 行依次约束 12 个角度、12 个关节速度和 12 个物体物理输出
S=zeros(24,n); Xbar=X;  % 状态偏差等于 S*du；本拍实测初态给定，因此 S 从零开始
jointNodes=zeros(24,N+1); sensitivity=zeros(24,n,N+1);
Rseq=repmat(c.R,N,1);  % 将式（22）的 12 个力矩权重复制到整个预测域
H=diag(Rseq); f=Rseq.*Ubar(:);  % 展开完整力矩 (Ubar+du) 的代价，保留关于 du 的二次项和一次项
scheduled=isfield(c,'bank');
if scheduled
    assert(nargin>=7 && k>=1 && k==floor(k) && k+N<=numel(c.bank),'方案 B 的预测窗口越界。');
end
for j=1:N+1
    if scheduled
        % 方案 B：按实际拍号取节点。偏差形式保留仿射截距与名义轨迹离散缺陷。
        b=c.bank(k+j-1);
        [out,C]=dualarm.bankOutput(b,Xbar,Ranchor);
        if j<=N
            A=b.A; B=b.B;
            next=b.fd+A*(Xbar-b.x)+B*(Ubar(:,j)-b.u);
        end
    elseif j<=N
        [next,A,B,out,C]=dualarm.linearStage(c,Xbar,Ubar(:,j),Ranchor);  % 沿名义力矩序列逐节点推进并线性化
    else
        [out,C]=dualarm.linearOutput(c,Xbar,Ranchor);  % 终端状态只有跟踪代价和状态约束，无后续控制阶段
    end
    Y=C*S;  % 式（21）：Y=C*S 是输出对整段输入偏移的灵敏度
    errorY=out(1:12)-refs(:,j);  % 前 12 个输出是物体位姿和位姿坐标导数
    errorY(4:6)=atan2(sin(errorY(4:6)),cos(errorY(4:6)));  % 同一局部欧拉角分支
    Ycost=Y(1:12,:);
    weight=c.Q;
    if j==N+1, weight=c.P; end  % 式（22）：仅最后一个输出节点采用 P = 10Q
    H=H+Ycost'*(weight.*Ycost);
    f=f+Ycost'*(weight.*errorY);
    rows=(j-1)*36+(1:36);  % 后 12 个物理输出用于限幅，另加两臂关节角及速度边界
    box(rows,:)=[S(c.iq,:);S(c.iv,:);Y(13:24,:)];
    centre(rows)=[Xbar(c.iq);Xbar(c.iv);out(13:24)];
    jointNodes(:,j)=Xbar; sensitivity(:,:,j)=S;
    if j<=N
        S=A*S;  % 式（19）的递推：既有影响左乘 A，当步力矩所在列再加 B
        cols=(j-1)*12+(1:12); S(:,cols)=S(:,cols)+B;
        Xbar=next;
    end
end
%% 节点不等式和关节力矩幅值约束
Aineq=[box;-box];
rhs=[repmat(hi,N+1,1)-centre;centre-repmat(lo,N+1,1)];
limits=repmat(c.limits,N,1); lb=-limits-Ubar(:); ub=limits-Ubar(:);  % 把完整力矩上下限换算为对 du 的上下限
H=(H+H')/2;
%% 式（27）至（37）：只约束当前实际施加的首步力矩
% internalMap 来自本拍真实 X 的闭链动力学。方案 B 只预存运动模型。
HI=internalMap(:,1:12); hI=internalMap(:,13);
result.beta=(1-c.alphaI)*(previousForce'*c.WI*previousForce)+c.epsilonI;
G=zeros(6,n); G(:,1:12)=c.sqrtWI*HI;
d=c.sqrtWI*(HI*Ubar(:,1)+hI); % 首个名义力矩必须计入内力仿射常数
clock=tic;
[du,result.method,result.violation]=dualarm.solveContraction(H,f,Aineq,rhs,lb,ub,G,d,result.beta,c);
result.solveTime=toc(clock);
%% 恢复完整力矩序列与预测状态
result.U=Ubar+reshape(du,12,N);  % 将 du 加回名义力矩，主程序只执行首列
result.force=HI*result.U(:,1)+hI;  % 当前 X、切换到新力矩后的采样内力
result.nodes=jointNodes;
for j=1:N+1
    result.nodes(:,j)=jointNodes(:,j)+sensitivity(:,:,j)*du;  % 还原线性预测节点，供闭链残差诊断
end
end
