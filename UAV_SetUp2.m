function [UAV] = UAV_SetUp2
%UAV_SETUP2 基于 DEM 的复杂山地环境（多峰山体风格）
% 设计目标：
% 1) 使用 DEM 栅格建模复杂山地（类似多峰连续曲面）
% 2) 与现有优化器接口兼容
% 3) 起点/终点的 X,Y 与 UAV_SetUp1 完全一致，仅调整 Z

%% 1) 任务空间与 DEM
xRange = [0, 875];
yRange = [0, 875];
zRange = [0.02, 20];   % km

[Zbase, demMeta] = loadTerrainDEM('ChrismasTerrain2.tif', zRange);
[Xg, Yg, Zkm] = buildMountainDEM(Zbase, xRange, yRange, zRange);

%% 2) 起终点（严格复用 UAV_SetUp1 的 X,Y，仅调整 Z）
S_xy = [   0,   0;
           0, 100;
         200,   0;
           0, 200 ];

G_xy = [ 875, 875;
         800, 875;
         875, 800;
         750, 850 ];

% 在对应地形高度基础上加入安全净空（km）
start_clearance = [2.6; 2.9; 2.7; 2.8];
goal_clearance  = [7.2; 7.6; 7.1; 7.4];

S_z = terrainAtPoints(S_xy, Xg, Yg, Zkm) + start_clearance;
G_z = terrainAtPoints(G_xy, Xg, Yg, Zkm) + goal_clearance;
S_z = min(max(S_z, zRange(1)+0.2), zRange(2)-5.0);
G_z = min(max(G_z, zRange(1)+4.0), zRange(2)-0.5);

UAV.S = [S_xy, S_z];
UAV.G = [G_xy, G_z];

UAV.PointNum = [32; 32; 32; 32];
UAV.PointDim = size(UAV.S, 2);
UAV.num      = size(UAV.S, 1);

%% 3) 基于 DEM 抽取威胁（把高山区域映射为避障威胁球）
[terrainThreats, radarThreats] = buildTerrainMenace(Xg, Yg, Zkm);
UAV.Menace.radar = radarThreats;
UAV.Menace.other = terrainThreats;

%% 4) 约束
UAV.limt.v     = 0.34*repmat([0.3, 0.7], UAV.num, 1);
UAV.limt.phi   = deg2rad(repmat([-30, 30], UAV.num, 1));
UAV.limt.theta = deg2rad(repmat([-20, 20], UAV.num, 1));
UAV.limt.h     = repmat(zRange, UAV.num, 1);
UAV.limt.x     = repmat(xRange, UAV.num, 1);
UAV.limt.y     = repmat(yRange, UAV.num, 1);
UAV.limt.z     = UAV.limt.h;

UAV.limt.L = zeros(UAV.num, 2);
for i =1:UAV.num
    zz.max = 1.5 * norm(UAV.G(i, :) - UAV.S(i, :));
    zz.min = 3;
    UAV.limt.L(i, :) = [zz.min, zz.max];
end

%% 5) 多机协同
UAV.tc = 6850;
UAV.ds = 40;

%% 6) DEM 元信息
UAV.DEM = struct();
UAV.DEM.X        = Xg;
UAV.DEM.Y        = Yg;
UAV.DEM.Zkm      = Zkm;
UAV.DEM.file     = demMeta.file;
UAV.DEM.rawMin   = demMeta.rawMin;
UAV.DEM.rawMax   = demMeta.rawMax;
UAV.DEM.gridSize = size(Zkm);
UAV.DEM.note     = 'XY 与 UAV_SetUp1 保持一致，仅调整 Z；山体为 DEM+多峰融合';

ErrorCheck(UAV)
end


function [Zkm, meta] = loadTerrainDEM(fname, zRange)
meta = struct('file', fname, 'rawMin', NaN, 'rawMax', NaN);
if exist(fname, 'file')
    A = imread(fname);
else
    warning('未找到 %s，回退到合成 DEM 底图。', fname);
    [xx, yy] = meshgrid(linspace(-1,1,320), linspace(-1,1,320));
    A = exp(-3.5*(xx.^2+yy.^2));
end

A = double(A);
if ndims(A) == 3
    A = mean(A, 3);
end
meta.rawMin = min(A(:));
meta.rawMax = max(A(:));

A = A - min(A(:));
A = A ./ max(max(A(:)), eps);

% 保留 DEM 作为低频基底
zLow  = zRange(1);
zHigh = zRange(2) * 0.55;
Zkm = zLow + (zHigh-zLow) * A;
end


function [Xg, Yg, Zkm] = buildMountainDEM(Zbase, xRange, yRange, zRange)
% 构造“图示风格”的多峰连续山地：DEM 基底 + 多个高斯峰
nx = 260; ny = 260;
[Xg, Yg] = meshgrid(linspace(xRange(1), xRange(2), nx), ...
                    linspace(yRange(1), yRange(2), ny));

% 将底图重采样到任务网格
x0 = linspace(xRange(1), xRange(2), size(Zbase,2));
y0 = linspace(yRange(1), yRange(2), size(Zbase,1));
[X0, Y0] = meshgrid(x0, y0);
Z0 = interp2(X0, Y0, Zbase, Xg, Yg, 'linear', min(Zbase(:)));

% 多峰参数 [cx, cy, amp, sx, sy]
pk = [
    120, 140,  9.5, 42, 36;
    240, 520, 11.0, 55, 48;
    410, 330, 12.5, 38, 34;
    560, 600, 10.0, 50, 42;
    690, 260, 11.8, 44, 40;
    760, 730,  9.2, 52, 46;
    330, 760,  8.7, 48, 52;
    520, 120, 10.5, 46, 36
    ];

Zpeaks = zeros(size(Xg));
for i = 1:size(pk,1)
    cx = pk(i,1); cy = pk(i,2);
    a  = pk(i,3); sx = pk(i,4); sy = pk(i,5);
    Zpeaks = Zpeaks + a * exp(-(((Xg-cx).^2)/(2*sx^2) + ((Yg-cy).^2)/(2*sy^2)));
end

% 融合：基底（DEM）+ 山峰场
Zmix = 0.40*Z0 + 0.95*Zpeaks;

% 平滑一次，保证曲面连续
K = [1 2 1; 2 4 2; 1 2 1] / 16;
Zmix = conv2(Zmix, K, 'same');

% 归一化到可飞行范围
Zmix = Zmix - min(Zmix(:));
Zmix = Zmix ./ max(max(Zmix(:)), eps);
Zkm = zRange(1) + (zRange(2)*0.88 - zRange(1)) * Zmix;
end


function z = terrainAtPoints(xy, Xg, Yg, Zkm)
z = interp2(Xg, Yg, Zkm, xy(:,1), xy(:,2), 'linear');
% 边界兜底
m = isnan(z);
if any(m)
    z(m) = min(Zkm(:));
end
end


function [otherThreats, radarThreats] = buildTerrainMenace(Xg, Yg, Zkm)
% 通过“高程阈值 + 栅格稀疏采样”提取山体威胁
q = quantile(Zkm(:), 0.68);
[nr, nc] = size(Zkm);
stepR = max(floor(nr/15), 1);
stepC = max(floor(nc/15), 1);

cand = [];
for r = 1:stepR:nr
    r2 = min(r+stepR-1, nr);
    for c = 1:stepC:nc
        c2 = min(c+stepC-1, nc);
        blk = Zkm(r:r2, c:c2);
        h = max(blk(:));
        if h >= q
            idx = find(blk==h, 1, 'first');
            [rb, cb] = ind2sub(size(blk), idx);
            rr = min(max(r+rb-1,1), nr);
            cc = min(max(c+cb-1,1), nc);

            x = Xg(rr,cc);
            y = Yg(rr,cc);
            z = Zkm(rr,cc);
            rad = 12 + 20*((h-q)/max(max(Zkm(:))-q, eps));
            cand = [cand; x, y, z, rad]; %#ok<AGROW>
        end
    end
end

if isempty(cand)
    cand = [mean(Xg(:)), mean(Yg(:)), max(Zkm(:))*0.7, 20];
end

% 简单去重
keep = true(size(cand,1),1);
for i = 1:size(cand,1)
    if ~keep(i), continue; end
    for j = i+1:size(cand,1)
        dxy = norm(cand(i,1:2)-cand(j,1:2));
        if dxy < 0.7*min(cand(i,4),cand(j,4))
            keep(j) = false;
        end
    end
end
otherThreats = cand(keep,:);

% 额外雷达威胁（增强“山口”区域绕行）
radarThreats = [260, 520, 8.0, 20;
                610, 340, 8.5, 20];
end


%% 程序自检
function ErrorCheck(UAV)

dim = UAV.PointDim;
if dim ~= size(UAV.G,2) || dim ~= size(UAV.Menace.radar,2)-1 || dim ~= size(UAV.Menace.other,2)-1
    if dim ~= size(UAV.G,2)
        error('仿真维度为%d，但目标点坐标为%d维', dim, size(UAV.G,2))
    else
        error('仿真维度为%d，但威胁点坐标为%d维', dim, size(UAV.Menace.radar,2)-1)
    end
end

num = UAV.num;
if num ~= size(UAV.G,1) || num ~= size(UAV.limt.v,1) || num ~= size(UAV.limt.phi,1) ...
        || num ~= size(UAV.limt.theta,1) || num ~= size(UAV.limt.h,1) || num ~= size(UAV.limt.x,1) ...
        || num ~= size(UAV.limt.y,1) || num ~= size(UAV.limt.z,1) || num ~= size(UAV.limt.L,1)
    if num ~= size(UAV.G,1)
        error('无人机个数为%d, 但目标点有%d个', num, size(UAV.G,1))
    else
        error('约束条件个数与无人机个数不一致')
    end
end

if num ~= size(UAV.PointNum, 1)
    error('无人机个数为%d, 但为%d个无人机设置了导航点', num, size(UAV.PointNum, 1))
end

MaxPoint = floor(UAV.limt.L(:,2) ./ UAV.limt.L(:,1)) - 1;
for i = 1 : UAV.num
    if UAV.PointNum(i) > MaxPoint(i)
        error('%d号无人机导航点个数超出任务需求，请尝试减少导航点个数', i)
    end
end

end