function results = main(mode)
%MAIN Reproduce the predictive allocation experiments from the project root.
%   MAIN runs the full study. MAIN('quick') runs a short study.
%   MAIN('check') only runs verification and the analytical mechanism example.
%   MAIN('figures') redraws saved full-study results without rerunning trials.
%   All adjustable settings are collected here; helpers are in one file.

if nargin == 0, mode = 'full'; end

%% Configuration
cfg.mode = char(mode);
cfg.seed = 20261002;
cfg.seeds = 1:20;
cfg.exactSeeds = 1:10;
cfg.gridSide = 20;
cfg.nRobots = 6;
cfg.nTasks = 24;
cfg.edgeLength = 1;               % m; agents stop at graph vertices
cfg.heterogeneity = 0.5;
cfg.massCoupling = 1;             % 0 is a counterfactual mass-coupling ablation
cfg.energyExponent = 1;           % P = c0*m^nu + c1*m*v
cfg.energyBudget = 650;           % J per nominal robot in the 20x20 case
cfg.energyScale = 1;
cfg.energyBoundFactor = 1;        % certified upper bound / nominal energy
cfg.actualEnergyFactor = 1;       % evaluation plant / nominal energy
cfg.mismatchBudgetScale = 0.5;    % stress the return constraint in BOTH mismatch cases
cfg.reserveFraction = 0.05;
cfg.payloadSupplyRatio = 1.7;     % total liquid / total task demand
cfg.demandRange = [0.04, 0.14];    % kg, indivisible service tasks
cfg.dryMass = 0.4;                % kg
cfg.thrust = 19.62;               % N
cfg.drag = 1;                    % kg/m
cfg.gravity = 9.81;              % m/s^2
cfg.hoverCoefficient = 8;        % W/kg^nu (units change with nu)
cfg.distanceCoefficient = 0.8;   % J/(kg*m)
cfg.pumpPower = 1;               % W
cfg.serviceRate = 0.03;           % kg/s
cfg.branchWidth = 3;
cfg.rolloutDecisions = 12;        % followed by the retained feasible suffix
cfg.localSearchPasses = 2;
cfg.localSearchCandidates = 500;
cfg.tolerance = 1e-9;
cfg.heterogeneityLevels = [0, 0.3, 0.6, 0.9];
cfg.couplingLevels = [0, 0.5, 1];
cfg.budgetLevels = [0.4, 0.65, 1];
cfg.scaling = [20, 6, 24; 40, 20, 80; 60, 50, 150];
cfg.scalingSeeds = 1:3;
cfg.makeFigures = true;
cfg.figureResolution = 600;
cfg.showFigures = false;         % figures mode opens the five MATLAB paper figures
cfg.figureFontSize = 8;          % pt at final IEEE print size (figures are not rescaled)
cfg.outputDir = fullfile(fileparts(mfilename('fullpath')), 'results');

if strcmp(cfg.mode, 'quick')
    cfg.seeds = 1:2;
    cfg.exactSeeds = 1:2;
    cfg.scaling = cfg.scaling(1,:);
    cfg.scalingSeeds = 1;
    cfg.rolloutDecisions = 5;
elseif strcmp(cfg.mode, 'figures')
    cfg.showFigures = ~batchStartupOptionUsed;   % no windows in matlab -batch
elseif ~ismember(cfg.mode, {'full','check'})
    error('Use main, main(''quick''), main(''check''), or main(''figures'').');
end

%% Run checks, generate matched scenarios, compare policies, and save results.
results = allocation_functions(cfg);
fprintf('\nResults saved under %s\n', cfg.outputDir);
end
