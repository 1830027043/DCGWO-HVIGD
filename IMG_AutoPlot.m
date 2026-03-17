function IMG_AutoPlot(solution, UAV)
%IMG_AUTOPLOT 自适应绘图函数（加入 Chaikin 曲线平滑，只影响画图）
% A方案：仅“可视化安全裕度”——让障碍画得更保守一些，肉眼不再像擦边
close all;

% ===== 可视化安全裕度（只影响画图，不影响优化）=====
safety_vis = 1.0;   % km，建议 0.30~1.00；想看起来更远就调大

% ===== 解的基本信息 =====
Tracks       = solution.Tracks;         % 航迹集合（cell）
Data         = solution.Alpha_Data;     % 最优航迹数据
Fitness_list = solution.Fitness_list;   % 适应度收敛曲线
Alpha_no     = solution.Alpha_no;       % α 解编号
Beta_no      = solution.Beta_no;        % β 解编号
Delta_no     = solution.Delta_no;       % γ 解编号

agent_no = Alpha_no;                    % 默认画 α 解

% ===== 1. 航迹图 =====
if UAV.PointDim < 3
    % ---------- 2D 仿真 ----------
    figure(1); clf; hold on;

    % 1) 画每架无人机的平滑航迹
    for i = 1:UAV.num
        % 中间离散点 [dim x K]
        P_mid = Tracks{agent_no, 1}.P{i, 1};

        % 构造包含起点/终点的 2D 点列 [N x 2]
        P2d = [UAV.S(i,1:2); ...
               P_mid(1:2,:).'; ...
               UAV.G(i,1:2)];

        % 只用于绘图的 Chaikin 平滑，不改变优化过程
        % nIter 可以根据需要调 1~3
        Q = chaikinSmooth_simple(P2d, 2);

        plot(Q(:,1), Q(:,2), 'LineWidth', 2);
    end

    % 2) 起点和终点
    for i = 1:UAV.num
        plot(UAV.S(i,1), UAV.S(i,2), 'ko', ...
             'LineWidth', 1, 'MarkerSize', 9);
        plot(UAV.G(i,1), UAV.G(i,2), 'p', ...
             'Color', 'k', 'LineWidth', 1.2, 'MarkerSize', 11);
    end

    % 3) 威胁区（雷达/其他：用圆表示）
    if isfield(UAV, 'Menace')
        if isfield(UAV.Menace, 'radar') && ~isempty(UAV.Menace.radar)
            for k = 1:size(UAV.Menace.radar,1)
                c = UAV.Menace.radar(k,:);   % [x,y,r]
                rvis = c(3) + safety_vis;    % ★A方案：可视化半径更保守
                rectangle('Position', [c(1)-rvis, c(2)-rvis, 2*rvis, 2*rvis], ...
                          'Curvature', [1 1], ...
                          'EdgeColor', 'k', 'LineStyle', '-', 'LineWidth', 1);
            end
        end
        if isfield(UAV.Menace, 'other') && ~isempty(UAV.Menace.other)
            for k = 1:size(UAV.Menace.other,1)
                c = UAV.Menace.other(k,:);   % [x,y,r]
                rvis = c(3) + safety_vis;    % ★A方案：可视化半径更保守
                rectangle('Position', [c(1)-rvis, c(2)-rvis, 2*rvis, 2*rvis], ...
                          'Curvature', [1 1], ...
                          'EdgeColor', [0 0.6 0.6], 'LineStyle', '--', 'LineWidth', 1);
            end
        end
    end

    % 4) 坐标轴与显示
    leg_str = cell(1, UAV.num+2);
    for i = 1:UAV.num
        leg_str{i} = ['Track', num2str(i)];
    end
    leg_str{UAV.num+1} = 'Start';
    leg_str{UAV.num+2} = 'End';
    legend(leg_str, 'Location', 'best');

    grid on; axis equal;
    dx = (max(UAV.limt.x(:,2))-min(UAV.limt.x(:,1)))*0.06;
    dy = (max(UAV.limt.y(:,2))-min(UAV.limt.y(:,1)))*0.06;
    xlim([min(UAV.limt.x(:,1))-dx, max(UAV.limt.x(:,2))+dx]);
    ylim([min(UAV.limt.y(:,1))-dy, max(UAV.limt.y(:,2))+dy]);
    xlabel('x(km)');
    ylabel('y(km)');
    title('路径规划图');

else
    % ---------- 3D 仿真 ----------
    figure(1); clf; hold on;

    % 0) 若存在 DEM，则优先显示连续山地曲面（更接近目标示意图）
    hasDEM = isfield(UAV, 'DEM') && isfield(UAV.DEM, 'X') && isfield(UAV.DEM, 'Y') && isfield(UAV.DEM, 'Zkm');
    if hasDEM
        % 为了避免地形看起来“悬空”，绘图时将 DEM 最低点对齐到 z=0
        Zdem = UAV.DEM.Zkm - min(UAV.DEM.Zkm(:));
        surf(UAV.DEM.X, UAV.DEM.Y, Zdem, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.98);
        shading interp;
        colormap(turbo);
        camlight headlight;
        lighting gouraud;
    end

    % 1) 画每架无人机的平滑 3D 航迹
    for i = 1:UAV.num
        % 中间离散点 [3 x K]
        P_mid = Tracks{agent_no, 1}.P{i, 1};

        % 构造包含起点/终点的 3D 点列 [N x 3]
        P3d = [UAV.S(i,1:3); ...
               P_mid.'; ...
               UAV.G(i,1:3)];

        % 只用于绘图的 Chaikin 平滑
        Q = chaikinSmooth_simple(P3d, 2);

        plot3(Q(:,1), Q(:,2), Q(:,3), 'LineWidth', 2.3);
    end

    % 2) 起点和终点
    for i = 1:UAV.num
        plot3(UAV.S(i,1), UAV.S(i,2), UAV.S(i,3), 'ko', ...
              'LineWidth', 1.4, 'MarkerSize', 13, 'MarkerFaceColor', 'w');
        plot3(UAV.G(i,1), UAV.G(i,2), UAV.G(i,3), 'p', ...
              'Color', 'k', 'LineWidth', 1.4, 'MarkerSize', 14, 'MarkerFaceColor', 'w');
    end

    % 3) 威胁区（雷达/其他）
    % 对 DEM 地形场景，默认不再画大量威胁球，避免出现“柱状/笼状遮挡”。
    showMenaceBall = ~hasDEM;
    if showMenaceBall && isfield(UAV, 'Menace')
        if isfield(UAV.Menace, 'radar') && size(UAV.Menace.radar,2) >= 4
            for k = 1:size(UAV.Menace.radar,1)
                c = UAV.Menace.radar(k,:);   % [x,y,z,r]
                rvis = c(4) + safety_vis;
                drawsphere(c(1), c(2), c(3), rvis, true);
            end
        end
        if isfield(UAV.Menace, 'other') && size(UAV.Menace.other,2) >= 4
            for k = 1:size(UAV.Menace.other,1)
                c = UAV.Menace.other(k,:);   % [x,y,z,r]
                rvis = c(4) + safety_vis;
                drawsphere(c(1), c(2), c(3), rvis, false);
            end
        end
    end

    % 4) 坐标轴与显示
    leg_str = cell(1, UAV.num+2);
    for i = 1:UAV.num
        leg_str{i} = ['Track', num2str(i)];
    end
    leg_str{UAV.num+1} = 'Start';
    leg_str{UAV.num+2} = 'End';
    legend(leg_str, 'Location', 'best');

    grid on;
    axis square;
    dx = (max(UAV.limt.x(:,2))-min(UAV.limt.x(:,1)))*0.06;
    dy = (max(UAV.limt.y(:,2))-min(UAV.limt.y(:,1)))*0.06;
    dz = (max(UAV.limt.z(:,2))-min(UAV.limt.z(:,1)))*0.06;
    xlim([min(UAV.limt.x(:,1))-dx, max(UAV.limt.x(:,2))+dx]);
    ylim([min(UAV.limt.y(:,1))-dy, max(UAV.limt.y(:,2))+dy]);
    if hasDEM
        % DEM 场景不再向下留白，避免底部出现明显空隙
        zUpper = max([UAV.limt.z(:,2); UAV.S(:,3); UAV.G(:,3)]);
        zlim([0, zUpper + 0.03*zUpper]);
    else
        zlim([min(UAV.limt.z(:,1))-dz, max(UAV.limt.z(:,2))+dz]);
    end
    xlabel('x(km)');
    ylabel('y(km)');
    zlabel('z(km)');
    title('路径规划图');
    view(42, 24);
end

% ===== 2. 适应度收敛曲线 =====
figure(2); clf;
plot(Fitness_list, 'k', 'LineWidth', 1);
grid on;
xlabel('iter');
ylabel('fitness');
title('适应度收敛曲线');

% ===== 3. 在命令行打印部分信息 =====
fprintf('\n—— 路径规划结果 ——\n');
fprintf('α 解编号：%d\n', Alpha_no);
fprintf('β 解编号：%d\n', Beta_no);
fprintf('δ 解编号：%d\n', Delta_no);
fprintf('无人机数量：%d\n', UAV.num);
fprintf('无人机导航点个数：'); fprintf('%d  ', UAV.PointNum); fprintf('\n');
fprintf('各机飞行距离 [km]：'); fprintf('%.2f  ', Data.L); fprintf('\n');
fprintf('各机飞行时间 [s]：'); fprintf('%.2f  ', Data.t); fprintf('\n');
fprintf('各机平均速度 [m/s]：'); fprintf('%.2f  ', Data.L./Data.t*1e3); fprintf('\n');
fprintf('总碰撞次数（含约束违背统计）：%d\n', Data.c);
fprintf('最终适应度：%.4f\n\n', Fitness_list(end));

% ===== 打印四个目标值 =====
if isfield(Data, 'J')
    fprintf('J1 路径冗余度     = %.4f\n', Data.J.J1);
    fprintf('J2 威胁+分离代价 = %.4f\n', Data.J.J2);
    fprintf('J3 高度偏差     = %.4f\n', Data.J.J3);
    fprintf('J4 平滑度       = %.4f\n', Data.J.J4);
end

end


%% ===== 辅助函数：绘制球体威胁区 =====
function drawsphere(a, b, c, R, useSurf)
% 以 (a,b,c) 为球心，R 为半径；useSurf = true 用 surf，否则 mesh
if nargin < 5
    useSurf = false;
end

% 生成单位球面数据
[x, y, z] = sphere(20);

% 缩放、平移
x = R * x + a;
y = R * y + b;
z = R * z + c;

if useSurf
    axis equal;
    surf(x, y, z);
    hold on;
else
    axis equal;
    mesh(x, y, z);
    hold on;
end

end