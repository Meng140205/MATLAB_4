function [z,method,violation]=solveContraction(H,f,Aineq,rhs,lb,ub,G,d,beta,c)
% 式（30）、（36）：用偏差坐标 z=U-Ubar，收缩约束为 ||G*z+d||^2 <= beta。
% H 正定，因为完整力矩代价 R 正定。先求仅含这一条二次约束的全局解。
% 如果它也满足所有线性限制，即是完整 QCQP 的最优解。
assert(isfinite(beta) && beta>=0,'V4:Beta','内力收缩右端必须非负。');
sol=H\[-f,G'];
z0=sol(:,1); Z=sol(:,2:end); w=G*z0+d;
z=z0; method="free";
if w'*w>beta
    % 对偶乘子 lambda >= 0。由驻点条件得到
    % z = z0-Z*lambda*(I+lambda*G*Z)^(-1)*w。
    % 特征分解后只需解一个严格单调的标量方程，避免反复分解 60 阶矩阵。
    M=G*Z;
    [V,s]=eig((M+M')/2,'vector');
    assert(all(s>0),'V4:Rank','当前内力映射不满行秩，检查机械臂构型。');
    a=V'*w;
    if beta==0
        z=z0-Z*(V*(a./s));  % 零半径与 G*z=-d 等价
        method="equality";
    else
        low=0; high=(norm(w)/sqrt(beta)-1)/min(s);
        for it=1:60
            mid=(low+high)/2;
            if sum((a./(1+mid*s)).^2)>beta
                low=mid;
            else
                high=mid;
            end
            if high-low<=1e-12*high, break; end
        end
        z=z0-Z*(V*(a./(s+1/high)));
        method="dual";
    end
end

% 原有运动约束或力矩上下限被触及时，联合处理所有约束。
% beta=0 时二次约束在可行点的梯度为零，直接使用六行线性等式。
if max([Aineq*z-rhs;lb-z;z-ub])>1e-9
    if beta==0
        [z,~,flag]=quadprog(H,f,Aineq,rhs,G,-d,lb,ub,[],c.qpOptions);
        method="equalityQP";
    else
        [z,~,flag]=fmincon(@objective,z,Aineq,rhs,[],[],lb,ub,@constraint,c.nlOptions);
        method="sqp";
    end
    if flag<=0 || isempty(z)
        error('V4:QCQP','QCQP 求解失败，退出标志 %d。',flag);
    end
end
if any(~isfinite(z)), error('V4:Nonfinite','力矩解出现非有限值。'); end
r=G*z+d;
violation=max([0;Aineq*z-rhs;lb-z;z-ub;r'*r-beta]);
if violation>1e-7
    error('V4:Constraint','QCQP 最大超限量 %.3g。',violation);
end

    function [value,grad]=objective(x)
        value=.5*x'*H*x+f'*x;
        grad=H*x+f;
    end
    function [ineq,eq,grad,gradEq]=constraint(x)
        force=G*x+d;
        ineq=force'*force-beta; eq=[];
        grad=2*G'*force; gradEq=[];
    end
end
