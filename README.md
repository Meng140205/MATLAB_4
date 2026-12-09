# Transport4 · 内力收缩 MPC

在 MATLAB R2023b 中打开当前目录的 run_transport4.m，点击“运行”。依赖 Robotics System Toolbox 和 Optimization Toolbox。工程已附 URDF 和运动预测模型表，无需连接虚拟机。脚本顶部可以修改时长、运动线性化方式、内力参数和终端权重倍数。

## 运行模式与参数

- 默认 useBank = true。第三版方案 B 提供 1005 个运动节点，来自同一 0° 工况下第三版纯 MATLAB 在线闭环。当前节点的内力映射每拍都由反馈状态重新求解。输出写入 results/bank。
- 将 useBank 改为 false 并点击运行，即按论文逐节点在线更新线性化矩阵。该模式计算较慢，结果写入 results/online。两种模式的结果应分别标注。两种模式均按论文第 V 节的实验设置采用显式 Euler 运动预测，独立全阶对象使用恒加速度位置更新和闭链投影。
- Q = 1000 I，终端 P = 10 Q，R = 0.01 I。闭环 20 s，周期 0.02 s，预测 5 步。保持关节和物体运动范围与力矩幅值限制。力矩步差仅作统计。
- WI = I，alphaI = 0.05，epsilonI = 0.05。固定松弛量为每拍右端的常数。若改变运动模型或工况，应提供匹配的纯 MATLAB 名义记录并运行 prepare_mpc_B(记录路径) 重建表，或选在线模式。改变 P 倍数、WI、alphaI 或 epsilonI 无需重建运动表。

## 代码与公式

1. run_planar_transport.m 用静态支承力矩求初始内力。第 k 拍在读到 X_k 后调用 jointDynamics.m，由式（37）最后六行得到物理内力映射。全阶对象用两侧抓取反力独立还原本拍内力，切换至新力矩时的左侧旋量作为下一拍反馈。
2. solveJointMPC.m 以 60 个力矩偏差为变量，目标函数始终使用完整力矩和跟踪误差，终端单独使用 P。第一步施加式（30），其余节点仅施加原运动及力矩限制。
3. solveContraction.m 借助正定矩阵分解及一个标量对偶乘子求解单二次约束问题。解满足全部线性限制时即为完整问题的最优解；线性限制冲突时以解析梯度调用 fmincon 联合求解。零半径时可改写为线性等式，必要时使用 quadprog。求解失败会停止并报告最后成功的时刻。
4. plot_transport4.m 输出五组 PNG 和可编辑 FIG。图 4 在同一坐标轴画机械臂 1 的六条完整关节力矩。图 5 展示 V、式（38）包络、最终上界和逐拍残差。

## 如何读结果

- planar_tracking.mat 中的 log.time 对应 1001 个状态，log.torque 和 log.fI 对应前 1000 个采样时刻（0 至 19.98 s）。tracking.csv 记录位姿跟踪，control.csv 含 12 路力矩、左臂质心内力旋量、V、beta、Vbound 和 VminusBeta。
- V 是六个力与力矩分量在指定 SI 数值坐标中的加权平方和。前 3 项单位 N，后 3 项 N·m。静态初值 V(-1) 约为零，正松弛允许 V 由小增大至 epsilonI/alphaI。当前参数下当拍上限为 0.95 V(k-1) + 0.05，最终界为 1。
- report.completed 表示时间走完。report.contractionPassed 核验逐拍不等式和理论包络，容差 1e-7。report.motionAccepted 沿用第三版跟踪验收（峰值 3 mm、末值 2 mm、姿态 1°）及实测限幅。report.accepted 还要求收缩与优化约束通过。局部位移约束以每拍当前状态为起点，不能保证累计跟踪误差小于 3 mm。
