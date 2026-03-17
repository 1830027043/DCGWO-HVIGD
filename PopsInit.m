function [WolfPops, Tracks] = PopsInit(UAV, SearchAgents, GreedyInit)
%POPSINIT 初始化狼群"位置"
% 覆盖版改动（必要且高收益）：
% - 用 Logistic 混沌序列生成初始群体（再映射到上下界），替代纯 rand。
%   这样即使不固定 rng，采样覆盖更均匀、方差更小，收敛更稳。
% - 不改变编码维度/变量意义，不新增文件。
if (nargin<3)
GreedyInit = false;
end

% 〇 程序自检
if SearchAgents < 4
    error('搜索智能体个数过少')
end

% ① 初始化解空间（混沌序列替代纯 rand）
dim = UAV.PointDim;  % 坐标轴维度

% 速度 n个无人机
lb_v = UAV.limt.v(:, 1)' ;    % 1*n
ub_v = UAV.limt.v(:, 2)' ;   % 1*n
U0v = chaos01(SearchAgents, UAV.num, 3.99); % (0,1)
V0 = U0v .* repmat(ub_v - lb_v, SearchAgents, 1) + repmat(lb_v, SearchAgents, 1);

% 航迹点
P0 = [];
for i = 1 : UAV.num
    lb = [UAV.limt.x(i, 1), UAV.limt.y(i, 1), UAV.limt.z(i, 1)] ;     % 1*3 维
    ub = [UAV.limt.x(i, 2), UAV.limt.y(i, 2), UAV.limt.z(i, 2)] ;    % 1*3 维
    if dim < 3
        lb = lb(1:2);      % 1*2 维
        ub = ub(1:2);      % 1*2 维
    end
    PointNum = UAV.PointNum(i);                  % 航迹点个数

    % --- 混沌初始化：先生成 (0,1) 的覆盖，再映射到 [lb,ub] ---
    U0p = chaos01(SearchAgents, dim*PointNum, 3.99);
    P_i = U0p .* repmat(ub - lb, SearchAgents, PointNum) + repmat(lb, SearchAgents, PointNum);
    
    % --- 改进：如果高度维度存在，让高度从起点到终点渐进变化 ---
    if dim >= 3
        z_start = UAV.S(i, 3);
        z_end = UAV.G(i, 3);
        z_diff = abs(z_end - z_start);
        
        % 高度值在P_i中的索引：第3列，第3+dim列，第3+2*dim列，...
        z_indices = 3:dim:dim*PointNum;
        
        if z_diff > 1e-6  % 如果起点终点高度不一致
            % 为每个agent生成从起点到终点的渐进高度
            for agent_idx = 1:SearchAgents
                % 基础渐进高度（线性插值）
                z_base = linspace(z_start, z_end, PointNum);
                
                % 添加随机扰动（但保持总体趋势）
                z_noise = (U0p(agent_idx, z_indices) - 0.5) * 0.3 * z_diff;  % 30%的扰动范围
                z_final = z_base + z_noise;
                
                % 确保在约束范围内
                z_final = min(max(z_final, lb(3)), ub(3));
                
                % 更新高度值
                P_i(agent_idx, z_indices) = z_final;
            end
        else
            % 如果起点终点高度一致，围绕目标高度初始化（添加小扰动）
            z_target = z_start;  % 目标高度
            h_min = lb(3);
            h_max = ub(3);
            h_span = max(h_max - h_min, eps);
            
            for agent_idx = 1:SearchAgents
                % 围绕目标高度生成，允许一定偏差（但不要太大）
                z_noise = (U0p(agent_idx, z_indices) - 0.5) * 0.15 * h_span;  % 15%的扰动范围
                z_final = z_target + z_noise;
                
                % 确保在约束范围内
                z_final = min(max(z_final, lb(3)), ub(3));
                
                % 更新高度值
                P_i(agent_idx, z_indices) = z_final;
            end
        end
    end

    % 贪婪生成法（从第二个航迹点开始生成贪婪点）
    if GreedyInit
        for k = 2 : PointNum
            ep = 0.2;      % 阈值
            m = rand();    % 变异量（这里保留极少随机扰动即可）
            if m >= ep
                % 下限是上一个航迹点，上限是终点
                lb2 = P_i(:, dim*(k-1)-dim+1:dim*(k-1));         % N*dim
                ub2 = repmat(UAV.G(i, 1:dim), SearchAgents, 1);  % N*dim
                % 贪婪段仍保留少量随机性，但用混沌序列保证覆盖更均匀
                Ug = chaos01(SearchAgents, dim, 3.99);
                P_i(:, dim*k-dim+1:dim*k) = Ug .* (ub2-lb2) + lb2;
            end
        end
    end

    P0 = [P0, P_i];
end

WolfPops.Pos = [P0, V0]; % 狼群位置

% ② 狼群位置上下限
lb = [];
ub = [];
for i = 1 : UAV.num
    lb_i = [UAV.limt.x(i, 1), UAV.limt.y(i, 1), UAV.limt.z(i, 1)] ;
    ub_i = [UAV.limt.x(i, 2), UAV.limt.y(i, 2), UAV.limt.z(i, 2)] ;
    if dim < 3
        lb_i = lb_i(1:2);
        ub_i = ub_i(1:2);
    end
    PointNum = UAV.PointNum(i);
    lb_i = repmat(lb_i, 1, PointNum);
    ub_i = repmat(ub_i, 1, PointNum);

    lb = [lb, lb_i];
    ub = [ub, ub_i];
end
lb = [lb, lb_v];
ub = [ub, ub_v];

WolfPops.PosDim = size(lb, 2);
WolfPops.lb = lb;
WolfPops.ub = ub;

% ③ 生成初始航迹
Tracks = Pops2Tracks(WolfPops, UAV);

clc
fprintf('>>算法初始化完成！\n\n')

end


%==================================================================
% Logistic 混沌序列（0,1）
% - 不依赖固定 rng：即使不 rng(0)，覆盖也比 rand 更均匀
% - 生成矩阵大小：nRow × nCol
%==================================================================
function U = chaos01(nRow, nCol, r)
% r 推荐 3.98~3.99
if nargin < 3
    r = 3.99;
end

N = nRow*nCol;
U = zeros(N,1);

% 初值：用一次 rand 取 (0,1) 且避开 0/1；即使不设 seed 也没问题
x = rand();
if x <= 1e-6, x = 0.1234567; end
if x >= 1-1e-6, x = 0.7654321; end

% 预热（burn-in）避免落入短周期
for k = 1:32
    x = r*x*(1-x);
end

for k = 1:N
    x = r*x*(1-x);
    if x <= 0, x = eps; end
    if x >= 1, x = 1-eps; end
    U(k) = x;
end

U = reshape(U, nRow, nCol);

% 轻微裁剪防御
U = min(max(U, 1e-6), 1-1e-6);
end
