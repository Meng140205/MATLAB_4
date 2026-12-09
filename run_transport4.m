%% 第四版 · 双臂方板搬运（纯 MATLAB）
% 打开本脚本，点击“运行”即可。所有仿真结果写入本工程的 results 目录。
cd(fileparts(mfilename('fullpath')));
simDuration = 20;          % 仿真秒数，随附运动模型表覆盖前 20 s
useBank = true;         % true 用方案 B 加速运动预测，false 按论文逐拍在线线性化
alphaI = 0.05;          % 式（28）的内力衰减系数
epsilonI = 0.05;        % 固定松弛参数，不参与优化
WI = eye(6);            % 式（27）中的权重，前 3 项为 N，后 3 项为 N·m
terminalFactor = 10;    % 终端权重 P = 10 Q

wallClock = tic;
report = run_planar_transport('simDuration',simDuration,'useBank',useBank, ...
    'alphaI',alphaI,'epsilonI',epsilonI,'WI',WI,'terminalFactor',terminalFactor);
fprintf('总耗时 %.2f 秒，结果目录 %s\n',toc(wallClock),report.outputDir);
assert(report.completed,'%s',report.stopReason);
fprintf('位置峰值 %.4f mm，V 峰值 %.8f，收缩最大超限 %.3g。\n', ...
    report.peakXYZ_mm,report.peakV,report.maxContractionViolation);
fprintf('内力收缩通过 %d，第三版跟踪指标通过 %d。\n', ...
    report.contractionPassed,report.motionAccepted);

