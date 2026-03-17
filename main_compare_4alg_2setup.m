clc; close all;
addpath(genpath(fileparts(mfilename('fullpath'))));

% ========== 可调参数 ==========
SearchAgents = 130;
Max_iter = 400;
rng(42,'twister');

algorithms = {
    'MOGWO_BWO', @MOGWO_BWO;
    'MOGWO_Original', @MOGWO_Original;
    'NSGA2_UAV', @NSGA2_UAV;
    'MOPSO_UAV', @MOPSO_UAV
}; 

setups = {
    %'UAV_SetUp1', @UAV_SetUp1; 
    'UAV_SetUp2', @UAV_SetUp2
}; 

if ~exist('results','dir'), mkdir('results'); end
if ~exist(fullfile('results','figures'),'dir'), mkdir(fullfile('results','figures')); end

results = repmat(struct('algorithm','','setup','','status','', ...
    'solution',[],'UAV',[],'error','','figPath','','convPath',''), size(algorithms,1), size(setups,1));

summaryRows = {};

for ai = 1:size(algorithms,1)
    algName = algorithms{ai,1};
    algFn = algorithms{ai,2};

    for si = 1:size(setups,1)
        setupName = setups{si,1};
        setupFn = setups{si,2};
        tag = sprintf('%s_%s', algName, setupName);

        fprintf('\n===== Run %s =====\n', tag);
        try
            rng(42,'twister');
            UAV = setupFn();
            solution = algFn(UAV, SearchAgents, Max_iter);

            IMG_AutoPlot(solution, UAV);
            title(sprintf('路径规划图 - %s', tag));
            figPath = fullfile('results','figures',[tag '_route.png']);
            convPath = fullfile('results','figures',[tag '_fitness.png']);

            saveas(figure(1), figPath);
            saveas(figure(2), convPath);

            results(ai,si).algorithm = algName;
            results(ai,si).setup = setupName;
            results(ai,si).status = 'ok';
            results(ai,si).solution = solution;
            results(ai,si).UAV = UAV;
            results(ai,si).figPath = figPath;
            results(ai,si).convPath = convPath;

            Data = solution.Alpha_Data;
            J1 = nan; J2 = nan; J3 = nan; J4 = nan;
            if isfield(Data,'J')
                if isfield(Data.J,'J1'), J1 = Data.J.J1; end
                if isfield(Data.J,'J2'), J2 = Data.J.J2; end
                if isfield(Data.J,'J3'), J3 = Data.J.J3; end
                if isfield(Data.J,'J4'), J4 = Data.J.J4; end
            end
            L_total = nan; t_total = nan; collision = nan;
            if isfield(Data,'L'), L_total = sum(Data.L(:)); end
            if isfield(Data,'t'), t_total = sum(Data.t(:)); end
            if isfield(Data,'c'), collision = Data.c; end

            summaryRows(end+1,:) = {algName, setupName, J1, J2, J3, J4, collision, L_total, t_total, figPath, convPath}; %#ok<AGROW>
        catch ME
            warning('Run failed: %s | %s', tag, ME.message);
            results(ai,si).algorithm = algName;
            results(ai,si).setup = setupName;
            results(ai,si).status = 'failed';
            results(ai,si).error = ME.message;

            summaryRows(end+1,:) = {algName, setupName, nan, nan, nan, nan, nan, nan, nan, '', ''}; %#ok<AGROW>
        end
    end
end

summaryTbl = cell2table(summaryRows, 'VariableNames', ...
    {'algorithm','setup','J1','J2','J3','J4','collision','L_total','t_total','route_fig','fitness_fig'});
writetable(summaryTbl, fullfile('results','summary_compare.csv'));
save(fullfile('results','results_workspace.mat'), 'results', 'summaryTbl');

fprintf('\n对比实验完成：results/summary_compare.csv\n');
