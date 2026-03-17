   clc; close all;  
addpath(genpath(fileparts(mfilename('fullpath'))));

SearchAgents = 130;
Max_iter = 400;
UAV = UAV_SetUp2 ;   % 或 UAV_SetUp / UAV_SetUp2 

 
solution = MOGWO_BWO(UAV, SearchAgents, Max_iter) ; 
 IMG_AutoPlot(solution, UAV);          
    