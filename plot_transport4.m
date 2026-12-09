function figs=plot_transport4(log,outputDir,limit)
if ~isfolder(outputDir), mkdir(outputDir); end
t=log.time; tk=t(1:end-1); figs=gobjects(5,1);  % 状态有初始和终止采样点；控制命令对应两个状态之间的区间，所以力矩时间序列少一个点。
%% 图 1：三个坐标方向的质心跟踪误差
figs(1)=figure('Name','XYZ tracking errors','Color','w');  % 图 1：显示板质心实际位置减参考位置的 x、y、z 分量，乘 1000 将 m 换算为 mm。
panels=tiledlayout(3,1,'TileSpacing','compact');
labels={'x','y','z'}; colors=lines(3);
for i=1:3
    nexttile; plot(t,1e3*log.xyzError(:,i),'LineWidth',1.4,'Color',colors(i,:));
    yline(0,':'); ylabel(sprintf('e_%s (mm)',labels{i})); grid on
end
xlabel('Time (s)'); title(panels,'Plate tracking error (actual - reference)');
%% 图 2：期望与实际的三维质心轨迹
figs(2)=figure('Name','3D plate trajectory','Color','w');  % 图 2：世界坐标系中的板质心轨迹，虚线为参考，实线为实际，圆圈为初始实际位置。
ax=axes(figs(2)); hold(ax,'on');
plot3(ax,log.refXYZ(:,1),log.refXYZ(:,2),log.refXYZ(:,3),'--','LineWidth',2.1);
plot3(ax,log.xyz(:,1),log.xyz(:,2),log.xyz(:,3),'-','LineWidth',1.15);
plot3(ax,log.xyz(1,1),log.xyz(1,2),log.xyz(1,3),'ko','MarkerFaceColor','w');
grid(ax,'on'); axis(ax,'equal'); view(ax,35,25);
xlabel(ax,'World x (m)'); ylabel(ax,'World y (m)'); zlabel(ax,'World z (m)');
legend(ax,'Reference','Actual','Initial COM','Location','best');
title(ax,'Plate centre of mass in world coordinates');
%% 图 3：板的姿态误差仍按物理旋转角评价
figs(3)=figure('Name','方板姿态误差','Color','w');
plot(t,log.attitudeDeg,'LineWidth',1.5);
grid on; xlim([0 t(end)]);
ylabel('姿态误差角 (°)'); xlabel('时间 (s)');
title('方板姿态跟踪误差');

%% 图 4：机械臂 1（左臂）的 6 个实际关节力矩共用一套时间轴和纵坐标
figs(4)=figure('Name','机械臂 1 的六关节力矩','Color','w','Position',[70 60 950 560]);
% 每拍内为零阶保持，最后一拍一直施加到 t(end)。
curves=stairs(t,[log.torque(:,1:6);log.torque(end,1:6)],'LineWidth',1.55);
palette=[.04 .31 .64; .78 .25 .08; .02 .52 .40; .55 .22 .64; .84 .54 .02; .16 .55 .76];
styles={'-','-','-','--','-.',':'};
for j=1:6
    curves(j).Color=palette(j,:);
    curves(j).LineStyle=styles{j};
end
grid on; xlim([0 t(end)]);
xlabel('时间 (s)'); ylabel('关节力矩 (N·m)');
title('机械臂 1 · 六个关节的实际驱动力矩');
legend(compose('关节 %d',1:6),'Location','southoutside','NumColumns',6);
%% 图 5：式（27）的采样内力二次型，以及式（28）、（38）的检验
figs(5)=figure('Name','内力收缩函数','Color','w','Position',[90 70 860 620]);
layout=tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;
plot(tk,log.V,'Color',[.02 .33 .62],'LineWidth',2.6); hold on
plot(tk,log.Vbound,'--','Color',[.88 .35 .05],'LineWidth',1.3);
yline(limit,':','Color',[.25 .25 .25],'LineWidth',1.3);
grid on; xlim([0 t(end)]); ylim([0 1.08*max([1e-12; log.V; log.Vbound; limit])]); ylabel('V_I(k)');
legend('全阶对象实测 V_I','式（38）理论包络','\epsilon / \alpha_I','Location','southeast');
title('内力收缩函数与理论上界');
nexttile;
plot(tk,log.contractionResidual,'Color',[.05 .47 .40],'LineWidth',1.2);
yline(0,'--','Color',[.35 .35 .35]); grid on; xlim([0 t(end)]);
ylabel('V_I(k) - \beta_k'); xlabel('时间 (s)');
title('逐拍收缩残差（理论值应小于或等于零）');

%% 保存 FIG 和 PNG
names={'01_xyz_tracking_errors','02_3d_trajectory','03_attitude_error',...
       '04_arm1_joint_torques','05_internal_V'};
for i=1:numel(figs)
    savefig(figs(i),fullfile(outputDir,[names{i} '.fig']));
    exportgraphics(figs(i),fullfile(outputDir,[names{i} '.png']),'Resolution',160);
end
end
