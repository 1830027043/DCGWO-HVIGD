function [report] = TrackDetect(Track, UAV)
%TRACKDETECT 判断航迹是否符合条件(一个agent的)

%% 无人机航迹检测

% 威胁检测
dim = UAV.PointDim;
M = [UAV.Menace.radar; UAV.Menace.other];

Threat = cell(UAV.num, 1);
Angle = cell(UAV.num, 1);
MiniTraj = cell(UAV.num, 1);
ProbPoint = cell(UAV.num, 1);

L = cell(UAV.num, 1);
Time = cell(UAV.num, 1);

L_mt = 0;
totalTime = zeros(UAV.num, 1);
totalL = zeros(UAV.num, 1);

for i = 1 : UAV.num
      PointNum = UAV.PointNum(i);
      Judge = zeros(1, PointNum+1);
      L_i = zeros(1, PointNum+1);
      Time_i = zeros(1, PointNum+1);
      Angle_i = zeros(1, PointNum+1);
      Traj_i = zeros(1, PointNum+1);
      ProbPoint_i = zeros(1, PointNum+1);

      l = 0;
      V = Track.V(i);
      for k = 1 : PointNum
            P2 = Track.P{i}(:, k)' ;
            if k == 1
                P1 = UAV.S(i, :);
                ZZ = P2 - P1;
                phi0 = atan2(ZZ(2), ZZ(1));
                phi1 = phi0;
                d_phi = phi1 - phi0;
                if dim > 2
                    theta0 = atan(ZZ(3) / sqrt(ZZ(1)^2 + ZZ(2)^2));
                    theta1 = theta0;
                    d_theta = theta1 - theta0;
                else
                    d_theta = 0;
                end
            else
                P1 = Track.P{i}(:, k-1)' ;
                ZZ = P2 - P1;
                phi1 = atan2(ZZ(2), ZZ(1));
                d_phi = phi1 - phi0;
                phi0 = phi1;
                if dim > 2
                    theta1 = atan(ZZ(3) / sqrt(ZZ(1)^2 + ZZ(2)^2));
                    d_theta = theta1 - theta0;
                    theta0 = theta1;
                else
                    d_theta = 0;
                end
            end

            [across, ~] = CheckThreat(P1, P2, M);
            Judge(k) = across;

            dl = norm(P1 - P2);
            l = l + dl;
            t = l / V;
            L_i(k) = l;
            Time_i(k) = t;

            if abs(d_phi) > UAV.limt.phi(i, 2)  ||  abs(d_theta) > UAV.limt.theta(i, 2)
                Angle_i(k) = true;
            else
                Angle_i(k) = false;
            end

            if dl < UAV.limt.L(i, 1)
                Traj_i(k) = true;
            else
                Traj_i(k) = false;
            end

            ProbPoint_i(k) = Angle_i(k) | Traj_i(k) | Judge(k);

            if k == PointNum
                P1 = UAV.G(i, :);
                [across, ~] = CheckThreat(P2, P1, M);
                Judge(k+1) = across;

                dl = norm(P1 - P2);
                l = l + dl;
                t = l / V;
                L_i(k+1) = l;
                Time_i(k+1) = t;

                ZZ = P1-P2;
                phi1 = atan2(ZZ(2), ZZ(1));
                d_phi = phi1 - phi0;
                if dim>2
                    theta1 = atan(ZZ(3) / sqrt(ZZ(1)^2 + ZZ(2)^2));
                    d_theta = theta1 - theta0;
                else
                    d_theta = 0;
                end

                if abs(d_phi) > UAV.limt.phi(i, 2)  ||  abs(d_theta) > UAV.limt.theta(i, 2)
                    Angle_i(k+1) = true;
                else
                    Angle_i(k+1) = false;
                end

                if dl < UAV.limt.L(i, 1)
                    Traj_i(k+1) = true;
                else
                    Traj_i(k+1) = false;
                end

                ProbPoint_i(k+1) = Angle_i(k+1) | Traj_i(k+1) | Judge(k+1);
            end
      end

      Threat(i) = {Judge};
      Angle(i) = {Angle_i};
      MiniTraj(i) = {Traj_i};
      ProbPoint(i) = {ProbPoint_i};

      L(i) = {L_i};
      Time(i) = {Time_i};
      L_mt = L_mt + l;
      totalTime(i) = t;
      totalL(i) = l;
end

% 多无人机碰撞检测（公共时间栅格插值）
d_safe = UAV.ds;        % 安全距离
CollideTimes = 0;       % 碰撞次数（按时间栅格计数）

t_end = max(totalTime);
if ~isfinite(t_end) || t_end <= 0
    t_end = 1;
end
Kmax = max(UAV.PointNum);
Ngrid = max(60, min(200, 20*Kmax));
t_grid = linspace(0, t_end, Ngrid);

PosGrid = cell(UAV.num,1);
for u = 1:UAV.num
    PosGrid{u} = interpUAVPosOnGrid(u, Track, UAV, Time{u}, t_grid);
end

for u = 1:UAV.num-1
    Pu = PosGrid{u}; % Ngrid×dim
    for v = u+1:UAV.num
        Pv = PosGrid{v};
        D = Pu - Pv;
        dist = sqrt(sum(D.^2,2));
        CollideTimes = CollideTimes + nnz(dist < d_safe);
    end
end

report.L_mt = L_mt;
report.Threat = Threat;
report.AngleProb = Angle;
report.TrajProb = MiniTraj;
report.ProbPoint = ProbPoint;
report.L = totalL;
report.time = totalTime;
report.col_times = CollideTimes;
end


%% ======================= 工具：插值到公共时间轴 =======================
function Pg = interpUAVPosOnGrid(u, Track, UAV, Time_u, t_grid)
% 输出 Pg: Ngrid×dim
dim = UAV.PointDim;
PointNum = UAV.PointNum(u);

% ---------- 防御：保证 Track.P{u} 形状是 dim×K ----------
Pu = Track.P{u};
if isempty(Pu)
    Pu = zeros(dim, PointNum);
end
% 如果是 K×dim，就转回 dim×K
if size(Pu,1) ~= dim && size(Pu,2) == dim
    Pu = Pu';
end
% 裁剪到 dim 行
if size(Pu,1) > dim
    Pu = Pu(1:dim,:);
end
% 补齐/裁剪到 PointNum 列
if size(Pu,2) < PointNum
    Pu = [Pu, repmat(Pu(:,end), 1, PointNum-size(Pu,2))];
elseif size(Pu,2) > PointNum
    Pu = Pu(:,1:PointNum);
end

% ---------- 关键修复：Pnode 必须是 (K+2)×dim 行向量堆叠 ----------
% 节点： [S; P1..PK; G]   每一行一个点 (1×dim)
Pnode = [UAV.S(u,1:dim); Pu(1:dim,:)'; UAV.G(u,1:dim)];   % (K+2)×dim

% 时间节点： [0, t1..tK, t_end]
tnode = zeros(PointNum+2,1);
tnode(1) = 0;
tu = Time_u(:);
if numel(tu) >= PointNum+1
    tnode(2:PointNum+1) = tu(1:PointNum);
    tnode(PointNum+2) = tu(PointNum+1);
elseif numel(tu) >= PointNum
    tnode(2:PointNum+1) = tu(1:PointNum);
    tnode(PointNum+2) = tu(end);
else
    tnode = linspace(0, 1, PointNum+2).';
end

for k = 2:numel(tnode)
    if tnode(k) < tnode(k-1)
        tnode(k) = tnode(k-1);
    end
end
if tnode(end) <= 0
    tnode(end) = max(t_grid);
end

Pg = zeros(numel(t_grid), dim);
for d = 1:dim
    y = Pnode(:,d);
    [tuniq, ia] = unique(tnode, 'stable');
    yuniq = y(ia);
    if numel(tuniq) >= 2
        Pg(:,d) = interp1(tuniq, yuniq, t_grid, 'pchip', 'extrap');
    else
        Pg(:,d) = yuniq(1);
    end
end
end


%% 穿越威胁区检测
function [across, across_num] = CheckThreat(P1, P2, M)
    O = M(:,1:end-1);
    R = M(:, end);

    total = 0;
    for i = 1 : size(O, 1)
         a = norm(P1 - P2);
         b = norm(P2 - O(i, :));
         c = norm(P1 - O(i, :));
         if c < R(i)
             isHit = true;
         elseif b < R(i)
             isHit = true;
         else
             dim = size(O, 2);
             if dim < 3
                 A = P1(2) - P2(2);
                 B = P2(1) - P1(1);
                 C = P1(1)*P2(2) - P2(1)*P1(2);
                 x = O(i, 1);
                 y = O(i, 2);
                 d = abs(A*x + B*y + C) / sqrt(A^2 + B^2);
             else
                 PP = P2 - P1;
                 PO = O(i, :) - P1;
                 d = norm(cross(PP, PO)) / a;
             end
             if d >= R(i)
                 isHit = false;
             elseif d > 0
                 cosP1 = (a^2 + c^2 - b^2) / (2*c*a);
                 cosP2 = (a^2 + b^2 - c^2) / (2*b*a);
                 if cosP1 > 0  &&  cosP2 > 0
                     isHit = true;
                 else
                     isHit = false;
                 end
             else
                 if a > b  &&  a > c
                    isHit = true;
                 else
                    isHit = false;
                 end
             end
         end

         if isHit
            total = total + 1;
         end
    end

    across = total > 0;
    across_num = total;
end


%% 碰撞检测（保留）
function [collide] = CheckCollide(P1, P2, d_safe)
    collide = norm(P1 - P2) < d_safe;
end
