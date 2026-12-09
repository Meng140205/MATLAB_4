function arm = loadArm(urdfFile, side, fingerPosition)%已查
arguments
    urdfFile (1,:) char
    side (1,:) char {mustBeMember(side,{'left','right'})}
    fingerPosition (1,2) double {mustBeFinite} = [0.01 0.01]
end
%% 建立以 world 为基准的单臂刚体树
doc = xmlread(urdfFile);
% 此仿真只用运动学与惯性。URDF 引用的外观网格位于独立的 ROS 包内。
for tag = {'visual','collision'}
    nodes = doc.getElementsByTagName(tag{1});
    for k = nodes.getLength-1:-1:0
        node = nodes.item(k);
        node.getParentNode.removeChild(node);
    end
end
tree = importrobot(xmlwrite(doc),'urdf','DataFormat','struct');
if strcmp(side,'left')
    removeBody(tree,'right_base_link');
else
    removeBody(tree,'left_base_link');
end
palm = [side '_pgc140_base_link'];

%% 固定夹指宽度并组装单臂参数
% 夹指位移固定，但质量、质心和转动惯量仍计入动力学。
config = homeConfiguration(tree);
fingerLinks = cell(1,2);
fingerPose = cell(1,2);
for k = 1:2
    prefix = sprintf('%s_pgc140_finger%d',side,k);
    fingerLinks{k} = [prefix '_link'];
    idx = strcmp({config.JointName},[prefix '_joint']);
    config(idx).JointPosition = fingerPosition(k);
    fingerPose{k} = getTransform(tree,config,fingerLinks{k},palm); %计算夹指实际位置
end
for k = 1:2
    fixed = rigidBodyJoint([fingerLinks{k} '_fixed'],'fixed');
    setFixedTransform(fixed,fingerPose{k});
    replaceJoint(tree,fingerLinks{k},fixed);
end
config = homeConfiguration(tree);
names = arrayfun(@(k)sprintf('%s_joint%d',side,k),1:6,'UniformOutput',false);
assert(isequal({config.JointName},names),'Unexpected arm joint order');
tree.DataFormat = 'column';
tree.Gravity = [0 0 -9.81];
arm = struct('side',side,'tree',tree,'tip',palm,'names',{names});

%% 提取关节限幅，供 MPC 组装约束
% 刚体树读取几何和惯性；URDF 的 effort、velocity 由控制器单独使用。
arm.lower = zeros(6,1); arm.upper = zeros(6,1);
arm.effort = zeros(6,1); arm.velocity = zeros(6,1);
arm.damping = zeros(6,1); arm.friction = zeros(6,1);
joints = doc.getElementsByTagName('joint');
for n = 0:joints.getLength-1
    node = joints.item(n);
    i = find(strcmp(names,char(node.getAttribute('name'))),1);
    if isempty(i) || ~node.hasAttribute('type'), continue; end
    limit = node.getElementsByTagName('limit').item(0);
    arm.lower(i) = str2double(char(limit.getAttribute('lower')));
    arm.upper(i) = str2double(char(limit.getAttribute('upper')));
    arm.effort(i) = str2double(char(limit.getAttribute('effort')));
    arm.velocity(i) = str2double(char(limit.getAttribute('velocity')));
    dyn = node.getElementsByTagName('dynamics').item(0);
    if ~isempty(dyn)
        arm.damping(i) = str2double(char(dyn.getAttribute('damping')));
        arm.friction(i) = str2double(char(dyn.getAttribute('friction')));
    end
end
end
