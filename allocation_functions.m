function results = allocation_functions(cfg)
%ALLOCATION_FUNCTIONS Scientific model, planners, checks, and reporting.
%   No Optimization, Symbolic Math, or Bioinformatics Toolbox is required.
for folder = {'figures','tables','logs'}
    if ~isfolder(fullfile(cfg.outputDir,folder{1}))
        mkdir(fullfile(cfg.outputDir,folder{1}));
    end
end
diary(fullfile(cfg.outputDir,'logs',['run_' cfg.mode '.log']));
cleanup = onCleanup(@() diary('off')); %#ok<NASGU>
if strcmp(cfg.mode,'figures')
    savedFile=fullfile(cfg.outputDir,'study_full.mat');
    assert(isfile(savedFile),'Run main first to create results/study_full.mat.');
    saved=load(savedFile,'results'); results=saved.results;
    cfg.mode='full';
    make_figures(results,cfg);
    fprintf('Redrew figures from saved full-study data; trials and timings were not rerun.\n');
    return;
end
fprintf('Predictive graph service study: %s, MATLAB %s\n', cfg.mode, version);
fprintf('Seed base %d; %d paired main trials.\n',cfg.seed,numel(cfg.seeds));
validate_configuration(cfg);
[checks,mechanism] = run_checks(cfg);
writetable(mechanism,fullfile(cfg.outputDir,'tables','ordering_mechanism.csv'));
if strcmp(cfg.mode,'check')
    results=struct('config',cfg,'checks',{checks},'mechanism',mechanism);
    return;
end
policies = {'distance','fixed','reactive','local_search','rollout_h1','rollout_frozen','rollout_h2'};
rows = struct([]);
examples = struct();

% Every policy sees the same task map, robots, physical model, and constraints.
for seed = cfg.seeds
    problem = make_problem(cfg,seed);
    [records,plans] = compare_policies(problem,cfg,policies,'primary',seed,0);
    rows = [rows; records]; %#ok<AGROW>
    if seed == cfg.seeds(1)
        examples.problem = problem; examples.plans = plans;
    end
    fprintf('Primary trial %d/%d complete.\n',seed,numel(cfg.seeds));
end

% Separate fixed platform heterogeneity from service-induced mass changes.
studyNames = {'heterogeneity','mass_coupling','budget','power_model','mismatch'};
studyValues = {cfg.heterogeneityLevels,cfg.couplingLevels,cfg.budgetLevels,1.5,[1,1.2]};
studyPolicies = {'reactive','local_search','rollout_h2'};
for study = 1:numel(studyNames)
    for level = studyValues{study}
        studyCfg = cfg;
        switch studyNames{study}
            case 'heterogeneity', studyCfg.heterogeneity = level;
            case 'mass_coupling', studyCfg.massCoupling = level;
            case 'budget', studyCfg.energyScale = level;
            case 'power_model', studyCfg.energyExponent = level;
            case 'mismatch'
                studyCfg.actualEnergyFactor = 1.2;
                studyCfg.energyBoundFactor = level;
                studyCfg.energyScale = cfg.mismatchBudgetScale;
        end
        for seed = cfg.seeds
            problem = make_problem(studyCfg,seed);
            currentPolicies=studyPolicies;
            if strcmp(studyNames{study},'mass_coupling')
                currentPolicies={'reactive','local_search','rollout_frozen','rollout_h2'};
            end
            records = compare_policies(problem,studyCfg,currentPolicies, ...
                studyNames{study},seed,level);
            rows = [rows; records]; %#ok<AGROW>
        end
        fprintf('%s level %.2f complete.\n',studyNames{study},level);
    end
end

for scale = 1:size(cfg.scaling,1)
    studyCfg = cfg;
    studyCfg.gridSide = cfg.scaling(scale,1);
    studyCfg.nRobots = cfg.scaling(scale,2);
    studyCfg.nTasks = cfg.scaling(scale,3);
    for seed = cfg.scalingSeeds
        problem = make_problem(studyCfg,seed);
        records = compare_policies(problem,studyCfg,studyPolicies,'scaling',seed,scale);
        rows = [rows; records]; %#ok<AGROW>
    end
    fprintf('Scaling: %d robots, %d tasks, %d vertices complete.\n', ...
        studyCfg.nRobots,studyCfg.nTasks,studyCfg.gridSide^2);
end

exactRows = struct([]);
for seed = cfg.exactSeeds
    small = cfg; small.gridSide = 8; small.nRobots = 2; small.nTasks = 6;
    small.rolloutDecisions = 6; small.energyBudget = 1500;
    problem = make_problem(small,seed);
    [records,plans] = compare_policies(problem,small,policies,'exact',seed,0);
    clockStart = tic;
    [optimal,enumerated] = exact_two_robot_plan(problem);
    exactTime = toc(clockStart);
    assert(lex_compare(optimal.objective,plans.reactive.objective,small.tolerance) <= 0);
    for k = 1:numel(records)
        assert(lex_compare(optimal.objective,plans.(policies{k}).objective,small.tolerance)<=0);
        records(k).exactResidual = optimal.objective(1);
        records(k).exactMakespan = optimal.objective(2);
        records(k).exactEnergy = optimal.objective(3);
        records(k).enumeratedPlans = enumerated;
        records(k).exactSeconds = exactTime;
        if abs(records(k).residualKg-optimal.objective(1)) < small.tolerance
            records(k).makespanGapPercent = 100*(records(k).makespanS/optimal.objective(2)-1);
        else
            records(k).makespanGapPercent = NaN;
        end
    end
    exactRows = [exactRows; records]; %#ok<AGROW>
    fprintf('Exact trial %d/%d: %d full-service candidates enumerated.\n', ...
        seed,numel(cfg.exactSeeds),enumerated);
end

results.config = cfg;
results.checks = checks;
results.mechanism = mechanism;
results.trials = struct2table(rows);
results.exact = struct2table(exactRows);
results.summary = summarize_trials(results.trials);
results.paired = paired_comparisons(results.trials);
results.examples = examples;
writetable(results.trials,fullfile(cfg.outputDir,'tables',['trials_' cfg.mode '.csv']));
writetable(results.exact,fullfile(cfg.outputDir,'tables',['exact_' cfg.mode '.csv']));
writetable(results.summary,fullfile(cfg.outputDir,'tables',['summary_' cfg.mode '.csv']));
writetable(results.paired,fullfile(cfg.outputDir,'tables',['paired_' cfg.mode '.csv']));
save(fullfile(cfg.outputDir,['study_' cfg.mode '.mat']),'results','-v7');
if cfg.makeFigures, make_figures(results,cfg); end
fprintf('\nChecks passed: %d. Main policy summary:\n',numel(checks));
disp(results.summary(strcmp(results.summary.study,'primary'),:));
end

function validate_configuration(c)
assert(c.nRobots >= 1 && c.nTasks >= 1 && c.gridSide >= 2);
assert(c.nTasks+c.nRobots <= c.gridSide^2);
assert(c.massCoupling >= 0 && c.massCoupling <= 1);
assert(c.energyExponent > 0 && c.branchWidth >= 1);
assert(c.reserveFraction >= 0 && c.reserveFraction < 1);
assert(c.energyBoundFactor >= 1 && c.payloadSupplyRatio > 0);
end

function P = make_problem(c,seed)
% Directed alternating one-way grid, as in the original 20x20 example.
rng(c.seed+seed,'twister');
n = c.gridSide; R = c.nRobots; K = c.nTasks;
[xx,yy] = ndgrid(1:n,1:n);
xy = [xx(:),yy(:)]*c.edgeLength;
source = zeros(2*n*(n-1),1); target = source; count = 0;
for y = 1:n
    for x = 1:n
        v = x+(y-1)*n;
        if x < n
            count = count+1;
            if mod(x+y,2) == 0, source(count)=v; target(count)=v+1;
            else, source(count)=v+1; target(count)=v; end
        end
        if y < n
            count = count+1;
            if mod(x+y,2) == 1, source(count)=v; target(count)=v+n;
            else, source(count)=v+n; target(count)=v; end
        end
    end
end
G = digraph(source,target,ones(count,1),n*n);
assert(max(conncomp(G,'Type','strong')) == 1,'Generated graph must be strongly connected.');
boundary = find(xx(:)==1 | xx(:)==n | yy(:)==1 | yy(:)==n);
depotNodes = boundary(round(linspace(1,numel(boundary),R)));
available = setdiff(1:n*n,depotNodes);
taskNodes = available(randperm(numel(available),K));
q = c.demandRange(1)+diff(c.demandRange)*rand(1,K);
% Zero-mean spreads retain equal fleet totals across heterogeneity levels.
spreads = zeros(R,6);
for j=1:6
    a=rand(R,1); a=a-mean(a); a=a/max(max(abs(a)),eps); spreads(:,j)=a;
end
h = c.heterogeneity;
dry = c.dryMass*(1+0.35*h*spreads(:,1));
payload = c.payloadSupplyRatio*sum(q)/R*(1+0.35*h*spreads(:,2));
thrust = c.thrust*(1+0.2*h*spreads(:,3));
drag = c.drag*(1+0.3*h*spreads(:,4));
rate = c.serviceRate*(1+0.4*h*spreads(:,5));
energy = c.energyBudget*(n/20)*(K/R/4)*c.energyScale*(1+0.25*h*spreads(:,6));
P.nRobots=R; P.nTasks=K; P.demand=q; P.structuralDry=dry; P.initialPayload=payload;
% Hold loaded mass fixed in the coupling ablation; lambda=0 retains ballast.
P.dry=dry+(1-c.massCoupling)*payload;
P.thrust=thrust; P.drag=drag; P.rate=rate; P.battery=energy;
P.c0=c.hoverCoefficient*ones(R,1); P.c1=c.distanceCoefficient*ones(R,1);
P.pump=c.pumpPower*ones(R,1); P.reserve=c.reserveFraction*energy;
P.massCoupling=c.massCoupling; P.nu=c.energyExponent; P.gravity=c.gravity;
P.edgeLength=c.edgeLength; P.bound=c.energyBoundFactor; P.actual=c.actualEnergyFactor;
P.tolerance=c.tolerance; P.graph=G; P.xy=xy;
P.depotNodes=depotNodes(:); P.taskNodes=taskNodes(:);
P.nodes=[P.depotNodes;P.taskNodes];
P.hops=distances(G,P.nodes,P.nodes,'Method','unweighted');
P.taskIndex=R+(1:K);
P.initialMass=dry+payload;
assert(all(thrust > P.initialMass*c.gravity),'Loaded mass exceeds thrust limit.');
end

function s = initial_state(P)
R=P.nRobots;
s.location=(1:R)'; s.payload=P.initialPayload; s.time=zeros(R,1);
s.energy=zeros(R,1); s.assigned=false(1,P.nTasks); s.routes=cell(R,1);
end

function [time,energy] = edge_cost(P,robot,mass)
% Exact acceleration/braking primitive; robust for long, saturated tanh cases.
A=P.drag(robot); T=P.thrust(robot); g=P.gravity;
assert(all(mass(:)>0) && all(T(:)>g*mass(:)),'Invalid mass or thrust.');
z=A.*P.edgeLength./mass;
r=sqrt(tanh(z));
% Stable atanh(sqrt(tanh(z))) without rounding the ratio to exactly one.
accelArgument=z+log1p(r)+0.5*log1p(exp(-2*z))-0.5*log(2);
rate=sqrt((A./mass).*(sqrt(T.^2-(mass*g).^2)./mass));
time=(accelArgument+atan(r))./rate;
energy=P.c0(robot).*mass.^P.nu.*time+P.c1(robot).*mass*P.edgeLength;
end

function [duration,energy] = service_cost(P,robot,payload,quantity)
duration=quantity./P.rate(robot);
mass=P.dry(robot)+P.massCoupling*payload;
newMass=mass-P.massCoupling*quantity;
if P.massCoupling > 0
    energy=P.c0(robot).*(mass.^(P.nu+1)-newMass.^(P.nu+1)) ...
        ./((P.nu+1)*P.massCoupling*P.rate(robot))+P.pump(robot).*duration;
else
    energy=(P.c0(robot).*mass.^P.nu+P.pump(robot)).*duration;
end
end

function actions = feasible_actions(P,s,ranking,limit)
% Every ranking shares this exact physical feasibility oracle.
if nargin<4, limit=Inf; end
remaining=find(~s.assigned);
actions=struct('robot',{},'task',{},'time',{},'energy',{},'score',{});
if isempty(remaining), return; end
R=P.nRobots; L=numel(remaining);
robot=(1:R)'; mass=P.dry+P.massCoupling*s.payload;
[edgeTime,edgeEnergy]=edge_cost(P,robot,mass);
hops=P.hops(s.location,P.taskIndex(remaining));
q=P.demand(remaining);
arrivalEnergy=s.energy+edgeEnergy.*hops;
duration=q./P.rate;
newPayload=s.payload-q;
newMass=P.dry+P.massCoupling*max(newPayload,0);
[~,newEdgeEnergy]=edge_cost(P,repmat(robot,1,L),newMass);
returnHops=P.hops(P.taskIndex(remaining),(1:R))';
% Avoid evaluating nonphysical masses for payload-infeasible candidate pairs.
safeQuantity=min(repmat(q,R,1),max(repmat(s.payload,1,L),0));
[~,serviceEnergy]=service_cost(P,repmat(robot,1,L),repmat(s.payload,1,L),safeQuantity);
energy=arrivalEnergy+serviceEnergy;
feasible=newPayload >= -P.tolerance & isfinite(hops) & isfinite(returnHops) ...
    & P.bound*(arrivalEnergy+edgeEnergy.*returnHops) <= P.battery-P.reserve+P.tolerance ...
    & P.bound*(energy+newEdgeEnergy.*returnHops) <= P.battery-P.reserve+P.tolerance;
time=s.time+edgeTime.*hops+duration;
switch ranking
    case 'distance', score=hops;
    case 'fixed'
        [initialTime,~]=edge_cost(P,robot,P.initialMass);
        score=s.time+initialTime.*hops+duration;
    otherwise, score=time;
end
[ri,ci]=find(feasible);
if isempty(ri), return; end
linear=sub2ind([R,L],ri,ci);
task=reshape(remaining(ci),[],1);
values=[score(linear),ri,task];
if limit==1
    % MATLAB's column-major order already breaks ties by task then robot.
    minimum=min(values(:,1)); tied=find(values(:,1)==minimum);
    tied=tied(ri(tied)==min(ri(tied)));
    [~,firstTask]=min(task(tied));
    order=tied(firstTask);
else
    [~,order]=sortrows(values,[1,2,3]);
    if numel(order)>limit
        nearest=order(1:limit-1);
        [~,heavy]=sortrows([-reshape(P.demand(task),[],1),values],[1,2,3,4]);
        heavy=heavy(~ismember(heavy,nearest));
        order=[nearest;heavy(1)];
    end
end
linear=linear(order);
actions=struct('robot',num2cell(ri(order)),'task',num2cell(task(order)), ...
    'time',num2cell(time(linear)),'energy',num2cell(energy(linear)), ...
    'score',num2cell(score(linear)));
end

function s = append_action(P,s,a)
i=a.robot; j=a.task;
assert(~s.assigned(j),'A task cannot be assigned twice.');
s.location(i)=P.taskIndex(j); s.payload(i)=s.payload(i)-P.demand(j);
s.time(i)=a.time; s.energy(i)=a.energy; s.assigned(j)=true;
s.routes{i}=[s.routes{i},j];
end

function plan = finish_plan(P,s)
robot=(1:P.nRobots)';
[te,ee]=edge_cost(P,robot,P.dry+P.massCoupling*s.payload);
back=P.hops(sub2ind(size(P.hops),s.location,robot));
plan.routes=s.routes; plan.state=s;
plan.finish=s.time+te.*back;
plan.energy=s.energy+ee.*back;
plan.objective=[sum(P.demand(~s.assigned)),max(plan.finish),sum(plan.energy)];
plan.feasible=all(P.bound*plan.energy <= P.battery-P.reserve+P.tolerance);
end

function plan = greedy_completion(P,s,ranking)
for step=1:P.nTasks
    actions=feasible_actions(P,s,ranking,1);
    if isempty(actions), break; end
    s=append_action(P,s,actions(1));
end
plan=finish_plan(P,s);
end

function objective = forecast_objective(P,plan,forecast)
if strcmp(forecast,'dynamic'), objective=plan.objective; return; end
% Matched ablation: rank completed candidates using frozen INITIAL mass,
% while feasibility, prefix states, and the incumbent guard use the true model.
time=zeros(P.nRobots,1); energy=time;
for i=1:P.nRobots
    route=plan.routes{i};
    locations=[i,P.taskIndex(route),i];
    index=sub2ind(size(P.hops),locations(1:end-1),locations(2:end));
    hops=sum(P.hops(index));
    [te,ee]=edge_cost(P,i,P.initialMass(i));
    duration=sum(P.demand(route))/P.rate(i);
    time(i)=te*hops+duration;
    energy(i)=ee*hops+(P.c0(i)*P.initialMass(i)^P.nu+P.pump(i))*duration;
end
objective=[plan.objective(1),max(time),sum(energy)];
end

function [best,first,calls] = lookahead(P,s,depth,width,forecast)
actions=feasible_actions(P,s,'reactive',width);
best=[]; first=[]; calls=0;
for k=1:numel(actions)
    child=append_action(P,s,actions(k));
    candidate=greedy_completion(P,child,'reactive'); calls=calls+1;
    if depth > 1
        [deeper,~,count]=lookahead(P,child,depth-1,width,forecast); calls=calls+count;
        if ~isempty(deeper) && lex_compare(forecast_objective(P,deeper,forecast), ...
                forecast_objective(P,candidate,forecast),P.tolerance)<0
            candidate=deeper;
        end
    end
    if isempty(best) || lex_compare(forecast_objective(P,candidate,forecast), ...
            forecast_objective(P,best,forecast),P.tolerance)<0
        best=candidate; first=actions(k);
    end
end
end

function [plan,calls] = rollout_plan(P,c,incumbent,horizon,forecast)
if nargin<5, forecast='dynamic'; end
s=initial_state(P); calls=0;
for step=1:min(P.nTasks,c.rolloutDecisions)
    [candidate,action,count]=lookahead(P,s,horizon,c.branchWidth,forecast); calls=calls+count;
    if ~isempty(candidate) && lex_compare(candidate.objective,incumbent.objective,P.tolerance)<0
        incumbent=candidate;
    else
        % Follow a head task of a retained suffix; ordering across robots is not time.
        action=[];
        available=feasible_actions(P,s,'reactive');
        for k=1:numel(available)
            i=available(k).robot; position=numel(s.routes{i})+1;
            if numel(incumbent.routes{i}) >= position && incumbent.routes{i}(position)==available(k).task
                action=available(k); break;
            end
        end
    end
    if isempty(action), break; end
    s=append_action(P,s,action);
    assert(extends_prefix(incumbent.routes,s.routes),'Lost feasible completion certificate.');
end
plan=incumbent;
end

function yes = extends_prefix(routes,prefix)
yes=true;
for i=1:numel(routes)
    n=numel(prefix{i});
    if numel(routes{i})<n || (n>0 && ~isequal(routes{i}(1:n),prefix{i})), yes=false; return; end
end
end

function comparison = lex_compare(a,b,tolerance)
comparison=0;
for k=1:numel(a)
    if a(k)<b(k)-tolerance, comparison=-1; return;
    elseif a(k)>b(k)+tolerance, comparison=1; return; end
end
end

function [plan,valid] = evaluate_routes(P,routes)
% Replays an explicitly ordered plan, independent of a planner's state cache.
s=initial_state(P); valid=true;
for i=1:P.nRobots
    for j=routes{i}
        if s.assigned(j), valid=false; plan=[]; return; end
        mass=P.dry(i)+P.massCoupling*s.payload(i);
        q=P.demand(j);
        if q>s.payload(i)+P.tolerance, valid=false; plan=[]; return; end
        [te,ee]=edge_cost(P,i,mass);
        hop=P.hops(s.location(i),P.taskIndex(j));
        back=P.hops(P.taskIndex(j),i);
        arrival=s.energy(i)+ee*hop;
        [ts,es]=service_cost(P,i,s.payload(i),q);
        [~,afterEdge]=edge_cost(P,i,mass-P.massCoupling*q);
        if ~isfinite(hop+back) || P.bound*(arrival+ee*back)>P.battery(i)-P.reserve(i)+P.tolerance ...
                || P.bound*(arrival+es+afterEdge*back)>P.battery(i)-P.reserve(i)+P.tolerance
            valid=false; plan=[]; return;
        end
        action=struct('robot',i,'task',j,'time',s.time(i)+te*hop+ts,'energy',arrival+es);
        s=append_action(P,s,action);
    end
end
plan=finish_plan(P,s);
valid=plan.feasible;
end

function [plan,evaluations] = local_search(P,c,plan)
% Stronger comparator: state-propagating relocate/insert neighborhood.
evaluations=0;
for pass=1:c.localSearchPasses
    best=plan;
    for task=1:P.nTasks
        routes=plan.routes;
        for i=1:P.nRobots, routes{i}(routes{i}==task)=[]; end
        for i=1:P.nRobots
            for position=0:numel(routes{i})
                trial=routes;
                trial{i}=[routes{i}(1:position),task,routes{i}(position+1:end)];
                [candidate,valid]=evaluate_routes(P,trial); evaluations=evaluations+1;
                if valid && lex_compare(candidate.objective,best.objective,P.tolerance)<0
                    best=candidate;
                end
                if evaluations>=c.localSearchCandidates, break; end
            end
            if evaluations>=c.localSearchCandidates, break; end
        end
        if evaluations>=c.localSearchCandidates, break; end
    end
    if lex_compare(best.objective,plan.objective,P.tolerance)>=0, break; end
    plan=best;
    if evaluations>=c.localSearchCandidates, break; end
end
end

function [records,plans] = compare_policies(P,c,policies,study,seed,level)
clockStart=tic; base=greedy_completion(P,initial_state(P),'reactive'); baseTime=toc(clockStart);
records=struct([]); plans=struct();
for k=1:numel(policies)
    policy=policies{k}; calls=0; clockStart=tic;
    switch policy
        case 'reactive', plan=base;
        case {'distance','fixed'}, plan=greedy_completion(P,initial_state(P),policy);
        case 'local_search', [plan,calls]=local_search(P,c,base);
        case 'rollout_h1', [plan,calls]=rollout_plan(P,c,base,1);
        case 'rollout_frozen', [plan,calls]=rollout_plan(P,c,base,2,'frozen');
        case 'rollout_h2', [plan,calls]=rollout_plan(P,c,base,2);
        otherwise, error('Unknown policy.');
    end
    seconds=toc(clockStart);
    if ismember(policy,{'local_search','rollout_h1','rollout_frozen','rollout_h2'}), seconds=seconds+baseTime; end
    if strcmp(policy,'reactive'), seconds=baseTime; end
    [verified,valid]=evaluate_routes(P,plan.routes);
    assert(valid && max(abs(verified.objective-plan.objective))<1e-7,'Plan replay mismatch.');
    if ismember(policy,{'local_search','rollout_h1','rollout_frozen','rollout_h2'})
        assert(lex_compare(plan.objective,base.objective,P.tolerance)<=0,'Incumbent was degraded.');
    end
    metrics=mission_metrics(P,plan);
    record=struct('study',study,'seed',seed,'level',level,'policy',policy, ...
        'robots',P.nRobots,'tasks',P.nTasks,'vertices',numnodes(P.graph), ...
        'residualKg',plan.objective(1),'plannedComplete',plan.objective(1)<P.tolerance, ...
        'completed',plan.objective(1)<P.tolerance && metrics.violatingRobots==0, ...
        'makespanS',plan.objective(2),'energyJ',P.actual*plan.objective(3), ...
        'integratedDemandKgS',metrics.integratedDemand, ...
        'minimumReserveMarginJ',metrics.minimumMargin,'violatingRobots',metrics.violatingRobots, ...
        'runtimeS',seconds,'candidateEvaluations',calls);
    records=[records;record]; %#ok<AGROW>
    plans.(policy)=plan;
end
end

function metrics = mission_metrics(P,plan)
% Integrated residual demand includes unserved tasks until mission termination.
area=plan.objective(1)*plan.objective(2);
minimum=inf(P.nRobots,1);
for i=1:P.nRobots
    location=i; payload=P.initialPayload(i); time=0; energy=0;
    minimum(i)=P.battery(i)-P.reserve(i);
    for j=plan.routes{i}
        mass=P.dry(i)+P.massCoupling*payload;
        [te,ee]=edge_cost(P,i,mass);
        hop=P.hops(location,P.taskIndex(j)); back=P.hops(P.taskIndex(j),i);
        time=time+te*hop; energy=energy+ee*hop;
        minimum(i)=min(minimum(i),P.battery(i)-P.reserve(i)-P.actual*(energy+ee*back));
        [ts,es]=service_cost(P,i,payload,P.demand(j));
        % Linear discharge reduces demand continuously during the service interval.
        area=area+P.demand(j)*(time+ts/2);
        time=time+ts; energy=energy+es; payload=payload-P.demand(j);
        [~,eeAfter]=edge_cost(P,i,P.dry(i)+P.massCoupling*payload);
        minimum(i)=min(minimum(i),P.battery(i)-P.reserve(i)-P.actual*(energy+eeAfter*back));
        location=P.taskIndex(j);
    end
end
metrics.integratedDemand=area;
metrics.minimumMargin=min(minimum);
metrics.violatingRobots=nnz(minimum < -1e-7);
end

function [best,count] = exact_two_robot_plan(P)
% Exhaustive full-service reference: all permutations and all two-route splits.
assert(P.nRobots==2 && P.nTasks<=7);
orders=perms(1:P.nTasks); best=[]; count=0;
for k=1:size(orders,1)
    for split=0:P.nTasks
        routes={orders(k,1:split);orders(k,split+1:end)};
        [candidate,valid]=evaluate_routes(P,routes); count=count+1;
        if valid && (isempty(best) || lex_compare(candidate.objective,best.objective,P.tolerance)<0)
            best=candidate;
        end
    end
end
assert(~isempty(best),'Exact experiment needs a feasible full-service plan.');
end

function [checks,mechanism] = run_checks(c)
checks={};
P=make_problem(c,91);
for mass=[0.3,0.5,1,1.2]
    [te,ee]=edge_cost(P,1,mass);
    a=P.drag(1)/mass; b=sqrt(P.thrust(1)^2-(mass*P.gravity)^2)/mass;
    r=sqrt(tanh(P.drag(1)*P.edgeLength/mass));
    td=atanh(r)/sqrt(a*b);
    reconstructed=(log(cosh(sqrt(a*b)*td))-log(cos(sqrt(a*b)*(te-td))))/a;
    assert(abs(reconstructed-P.edgeLength)<1e-10 && ee>0);
end
checks{end+1}='Closed-form edge time satisfies acceleration/braking distance equations';
for exponent=[1,1.5]
    P.nu=exponent;
    [duration,energy]=service_cost(P,1,P.initialPayload(1),0.02);
    numeric=integral(@(t) P.c0(1)*(P.initialMass(1)-P.massCoupling*P.rate(1)*t).^exponent+P.pump(1),0,duration);
    assert(abs(energy-numeric)<1e-9);
end
checks{end+1}='Service energy agrees with independent numerical quadrature';
P.nu=c.energyExponent;
base=greedy_completion(P,initial_state(P),'reactive');
[replayed,valid]=evaluate_routes(P,base.routes);
assert(valid && max(abs(base.objective-replayed.objective))<1e-8);
checks{end+1}='Independent route replay agrees with cached planner states';
testCfg=c; testCfg.rolloutDecisions=3;
for horizon=1:2
    improved=rollout_plan(P,testCfg,base,horizon);
    assert(lex_compare(improved.objective,base.objective,c.tolerance)<=0);
end
checks{end+1}='Retained-incumbent rollout preserves feasibility and objective';
bad=P; bad.initialPayload(:)=0; bad.initialMass=bad.dry;
empty=greedy_completion(bad,initial_state(bad),'reactive');
assert(abs(empty.objective(1)-sum(P.demand))<1e-9);
checks{end+1}='No-payload case reports all demand unserved';
bad=P; bad.battery(:)=0; bad.reserve(:)=0;
empty=greedy_completion(bad,initial_state(bad),'reactive');
assert(abs(empty.objective(1)-sum(P.demand))<1e-9);
checks{end+1}='No-energy case terminates and reports residual demand';
bad=P; bad.hops(:,bad.taskIndex(1))=Inf;
empty=greedy_completion(bad,initial_state(bad),'reactive');
assert(~empty.state.assigned(1));
checks{end+1}='Unreachable task is not silently assigned';
bad=P; bad.actual=1.2; bad.bound=1.2;
safe=greedy_completion(bad,initial_state(bad),'reactive');
metrics=mission_metrics(bad,safe);
assert(metrics.minimumMargin>=-1e-7);
checks{end+1}='Energy envelope protects tested arrival/departure return margins';
duplicate=base.routes;
served=find(base.state.assigned,1);
duplicate{1}=[duplicate{1},served];
[~,valid]=evaluate_routes(P,duplicate);
assert(~valid);
checks{end+1}='Duplicate task service is rejected';

% A symmetric metric diagnostic; the main Monte Carlo graphs remain directed.
M=mechanism_problem(P);
[near,nearValid]=evaluate_routes(M,{[1,2]});
[large,largeValid]=evaluate_routes(M,{[2,1]});
assert(nearValid && largeValid && large.objective(2)<near.objective(2) ...
    && large.objective(3)<near.objective(3));
assert(abs(near.objective(2)-29.923773852575820)<1e-10);
assert(abs(large.objective(3)-239.838626718747093)<1e-9);
mechanism=table({'near_first';'larger_first'},[near.objective(2);large.objective(2)], ...
    [near.objective(3);large.objective(3)],'VariableNames',{'order','makespanS','energyJ'});
checks{end+1}='Two-task ordering reversal matches an independently derived numerical example';

uncoupled=c; uncoupled.massCoupling=0;
U=make_problem(uncoupled,91);
assert(max(abs(U.initialMass-P.initialMass))<1e-12);
assert(max(abs(U.demand-P.demand))<1e-12);
checks{end+1}='Mass-coupling ablation preserves loaded masses and task demand';
fprintf('Passed %d verification checks.\n',numel(checks));
end

function M = mechanism_problem(P)
% Section V instance: one robot, depot o, near task a, farther and larger task b.
M=P; M.nRobots=1; M.nTasks=2; M.demand=[0.1,0.5];
M.structuralDry=0.4; M.dry=0.4; M.initialPayload=0.8; M.initialMass=1.2;
M.thrust=19.62; M.drag=1; M.rate=0.03; M.battery=650; M.reserve=32.5;
M.c0=8; M.c1=0.8; M.pump=1; M.massCoupling=1; M.nu=1;
M.gravity=9.81; M.edgeLength=1; M.bound=1; M.actual=1;
M.hops=[0,5,6;5,0,9;6,9,0]; M.taskIndex=[2,3];
end

function summary = summarize_trials(T)
keys=unique(T(:,{'study','level','policy'}),'rows','stable'); rows=struct([]);
for k=1:height(keys)
    mask=strcmp(T.study,keys.study{k}) & T.level==keys.level(k) & strcmp(T.policy,keys.policy{k});
    A=T(mask,:); complete=A.completed;
    record=struct('study',keys.study{k},'level',keys.level(k),'policy',keys.policy{k}, ...
        'trials',height(A),'completionRate',mean(complete), ...
        'plannedCompletionRate',mean(A.plannedComplete),'meanResidualKg',mean(A.residualKg), ...
        'meanMakespanS',mean(A.makespanS),'meanEnergyJ',mean(A.energyJ), ...
        'meanIntegratedDemandKgS',mean(A.integratedDemandKgS), ...
        'meanRuntimeS',mean(A.runtimeS),'maxRuntimeS',max(A.runtimeS), ...
        'violatingTrials',nnz(A.violatingRobots),'minReserveMarginJ',min(A.minimumReserveMarginJ));
    rows=[rows;record]; %#ok<AGROW>
end
summary=struct2table(rows);
end

function paired = paired_comparisons(T)
keys=unique(T(:,{'study','level'}),'rows','stable'); rows=struct([]);
for k=1:height(keys)
    A=T(strcmp(T.study,keys.study{k}) & T.level==keys.level(k),:);
    base=A(strcmp(A.policy,'reactive'),:);
    alternatives=unique(A.policy,'stable');
    for j=1:numel(alternatives)
        if strcmp(alternatives{j},'reactive'), continue; end
        B=A(strcmp(A.policy,alternatives{j}),:);
        [~,ia,ib]=intersect(base.seed,B.seed,'stable');
        complete=base.completed(ia) & B.completed(ib);
        improvement=100*(base.makespanS(ia(complete))-B.makespanS(ib(complete)))./base.makespanS(ia(complete));
        n=numel(improvement);
        if n==0, average=NaN; low=NaN; high=NaN;
        else
            average=mean(improvement);
            if n>1, half=1.96*std(improvement)/sqrt(n); else, half=NaN; end
            low=average-half; high=average+half;
        end
        record=struct('study',keys.study{k},'level',keys.level(k),'policy',alternatives{j}, ...
            'pairedCompleteTrials',n,'meanMakespanImprovementPercent',average, ...
            'normal95Lower',low,'normal95Upper',high);
        rows=[rows;record]; %#ok<AGROW>
    end
end
paired=struct2table(rows);
end

function make_figures(results,c)
% Redraw saved measurements at final IEEE print size; no trial is rerun.
% Widths equal \columnwidth (252 pt) or \textwidth (516 pt), so LaTeX includes
% each PDF without scaling and every label keeps its stated point size.
S=figure_style(c);
T=results.trials; E=results.exact;
mechanism_figure(c,S);
comparison_figure(T,E,S,c);
sensitivity_figure(T,S,c);
resource_figure(T,S,c);
scaling_figure(T,S,c);
route_figure(results,S,c);
exact_figure(E,S,c);
fprintf('Saved seven figure sets as vector PDF, %d-DPI PNG, and editable FIG.\n',c.figureResolution);
end

function S = figure_style(c)
% One visual vocabulary for every figure. Okabe-Ito hues remain distinct under
% common color-vision deficiencies; line styles and markers survive grayscale.
S.key={'distance','fixed','reactive','local_search','rollout_h1','rollout_frozen','rollout_h2'};
S.label={'Distance','Fixed ranking','Reactive','Relocation','Rollout H1','Frozen H2','Rollout H2'};
S.color=[.60 .60 .60; .34 .71 .91; .12 .12 .12; .84 .37 .00; .80 .47 .65; .00 .62 .45; .00 .45 .70];
S.marker={'o','o','s','^','v','d','o'};
S.line={':',':','--','-.',':','--','-'};
S.font='Times New Roman'; S.size=c.figureFontSize; S.small=c.figureFontSize-1;
S.single=8.89; S.double=18.2034;       % IEEEtran \columnwidth and \textwidth (cm)
S.ink=[.12 .12 .12]; S.muted=[.42 .42 .42]; S.grid=[.88 .89 .91];
S.outcome=[.00 .62 .45; .80 .82 .85; .70 .09 .17];  % complete/incomplete certified, failed
end

function mechanism_figure(c,S)
% Section V example: equal service time, but serving b first lightens the 9-hop leg.
M=mechanism_problem(make_problem(c,91));
H=4.95; f=paper_figure('Two-task ordering mechanism',S.single,H);
span=[-1,6;-1.15,6.35]; side=3.1*diff(span(2,:))/diff(span(1,:));   % equal aspect, aligned top
ax=paper_axes(f,[.05,4.05-side,3.1,side],S);
[gx,gy]=meshgrid(0:5,0:5);
plot(ax,gx(:),gy(:),'o','MarkerSize',1.7,'MarkerFaceColor',[.74,.76,.79],'MarkerEdgeColor','none');
loop=[0,0;5,0;5,5;1,5;0,5;0,0];
plot(ax,loop(:,1),loop(:,2),'-','Color',[.60,.62,.65],'LineWidth',1);
plot(ax,0,0,'s','MarkerSize',7,'MarkerFaceColor','w','MarkerEdgeColor',S.ink,'LineWidth',1);
place=[5,0;1,5];
for j=1:2
    plot(ax,place(j,1),place(j,2),'o','MarkerSize',14*sqrt(M.demand(j)/0.5), ...
        'MarkerFaceColor',[.30,.31,.33],'MarkerEdgeColor','w','LineWidth',.6);
end
note={'FontName',S.font,'FontSize',S.small,'Color',S.muted};
text(ax,0,-.75,'depot \ito','HorizontalAlignment','center','FontName',S.font,'FontSize',S.size);
text(ax,5,-.75,sprintf('\\ita\\rm: %.1f kg',M.demand(1)),'HorizontalAlignment','center', ...
    'FontName',S.font,'FontSize',S.size);
text(ax,1,5.85,sprintf('\\itb\\rm: %.1f kg',M.demand(2)),'HorizontalAlignment','center', ...
    'FontName',S.font,'FontSize',S.size);
% Hop distances in the notation of Proposition 1, next to the legs they measure.
note{4}=S.size;
text(ax,2.5,.55,sprintf('{\\itd_a} = %d',M.hops(1,2)),'HorizontalAlignment','center',note{:});
text(ax,.28,2.5,sprintf('{\\itd_b} = %d',M.hops(1,3)),'HorizontalAlignment','left',note{:});
text(ax,4.72,2.5,sprintf('{\\itd_{ab}} = %d',M.hops(2,3)),'HorizontalAlignment','right',note{:});
daspect(ax,[1,1,1]); set(ax,'XLim',span(1,:),'YLim',span(2,:));
title(ax,'(a) Instance'); ax.Visible='off'; ax.Title.Visible='on';

ax=paper_axes(f,[4.2,.95,4.55,3.1],S);
orders={[1,2],[2,1]}; names={'Near first','Farther first'}; style=[3,7];
% Labels sit beside each highlighted leg, clear of the other route's curve.
handles=gobjects(1,2); anchor=[2,1]; labelX=[.6,-.6]; labelY=[1.13,.672]; align={'left','right'};
for k=1:2
    [t,m,legs]=route_profile(M,orders{k});
    plan=evaluate_routes(M,orders(k));
    assert(abs(t(end)-plan.objective(2))<1e-9,'Mass profile and route replay disagree.');
    j=style(k); long=legs(legs(:,4)==max(legs(:,4)),:);
    plot(ax,long(1:2),long([3,3]),'-','Color',tint(S.color(j,:),.62),'LineWidth',4);
    handles(k)=plot(ax,t,m,'LineStyle',S.line{j},'Color',S.color(j,:),'LineWidth',1.25, ...
        'DisplayName',sprintf('%s: %.2f s, %.1f J',names{k},plan.objective(2),plan.objective(3)));
    text(ax,long(anchor(k))+labelX(k),labelY(k),sprintf('%d-hop leg, %.1f kg',long(4),long(3)), ...
        'HorizontalAlignment',align{k},'VerticalAlignment','middle', ...
        'FontName',S.font,'FontSize',S.small,'Color',S.color(j,:));
end
set(ax,'XLim',[0,31],'XTick',0:10:30,'YLim',[.55,1.25],'YTick',.6:.2:1.2,'YGrid','on','XGrid','on');
ax.YAxis.TickLabelFormat='%.1f';
xlabel(ax,'Time (s)'); ylabel(ax,'Effective mass (kg)'); title(ax,'(b) Mass along each route');
top_legend(ax,handles,S,H,[0,S.single]);
save_figure(f,'mechanism',c);
end

function [t,m,legs] = route_profile(P,route)
% Effective mass of robot 1: constant on edges and linear during dispensing.
payload=P.initialPayload(1); location=1; mass=@(p) P.dry(1)+P.massCoupling*p;
t=0; m=mass(payload); legs=zeros(0,4); stops=[P.taskIndex(route),1];
for k=1:numel(stops)
    hop=P.hops(location,stops(k)); edgeTime=edge_cost(P,1,mass(payload));
    legs(end+1,:)=[t(end),t(end)+edgeTime*hop,mass(payload),hop]; %#ok<AGROW>
    t(end+1)=legs(end,2); m(end+1)=m(end); %#ok<AGROW>
    if k<=numel(route)
        q=P.demand(route(k)); duration=service_cost(P,1,payload,q); payload=payload-q;
        t(end+1)=t(end)+duration; m(end+1)=mass(payload); %#ok<AGROW>
    end
    location=stops(k);
end
end

function comparison_figure(T,E,S,c)
% Policy rows are shared: makespans, paired contrasts with H2, and exact gaps.
A=T(strcmp(T.study,'primary'),:); n=numel(S.key);
H=6.05; bottom=.98; axisH=H-bottom-.5;
lefts=[2.05,8.0,14.15]; widths=[5.15,4.15,3.1];
limits={[28,61],[-14,47],[-3,57]}; ticks={30:10:60,-10:10:40,0:25:50};
names={'Return makespan (s)','Paired reduction by H2 (%)','Gap to exact makespan (%)'};
heads={'(a) Primary missions','(b) H2 against each policy','(c) Exact reference'};
f=paper_figure('Primary and exact-reference results',S.double,H);
for panel=1:3
    ax=paper_axes(f,[lefts(panel),bottom,widths(panel),axisH],S);
    set(ax,'YDir','reverse','YLim',[.42,n+.58],'XLim',limits{panel}, ...
        'XTick',ticks{panel},'XGrid','on','YColor','none');
    scale=[widths(panel)/diff(limits{panel}),axisH/(n+.16),.36];
    for k=1:n-1, plot(ax,limits{panel},[k,k]+.5,'-','Color',S.grid,'LineWidth',.4); end
    if panel>1, plot(ax,[0,0],[.42,n+.58],'-','Color',S.muted,'LineWidth',.6); end
    notes=repmat({''},1,n);
    for k=1:n
        color=S.color(k,:);
        switch panel
            case 1, v=seed_values(A,S.key{k},'makespanS');
            case 2
                if k==n
                    text(ax,1.5,k,'reference','FontName',S.font,'FontSize',S.small, ...
                        'FontAngle','italic','Color',S.muted,'VerticalAlignment','middle');
                    continue;
                end
                [v,win,tie,loss]=paired_reduction(T,'primary',0,'rollout_h2',S.key{k});
                notes{k}=sprintf('%d/%d/%d',win,tie,loss);
            case 3
                v=seed_values(E,S.key{k},'makespanGapPercent');
                notes{k}=sprintf('%d/%d',sum(abs(v)<1e-6),numel(v));
        end
        strip_row(ax,v,k,color,scale);
        if panel==2
            half=1.96*std(v)/sqrt(numel(v));
            plot(ax,mean(v)+[-half,half],[k,k],'-','Color',color,'LineWidth',1.6);
        end
        mean_marker(ax,mean(v),k,color,S);
    end
    xlabel(ax,names{panel}); title(ax,heads{panel});
    if panel==1, row_labels(ax,S.label,1:n,S,scale(1),n);
    elseif panel==2, side_notes(ax,'W/T/L',notes,1:n,S,scale(1));
    else, side_notes(ax,'Opt.',notes,1:n,S,scale(1)); end
end
save_figure(f,'policy_comparison',c);
end

function sensitivity_figure(T,S,c)
% Columns are sweeps; rows give mean makespan and paired reduction versus reactive.
studies={'heterogeneity','mass_coupling'}; members={[3,4,7],[3,4,6,7]};
names={'Platform heterogeneity, \it\chi','Mass coupling, \it\lambda'};
heads={'(a) Fixed fleet totals','(b) Fixed loaded mass';'(c)','(d)'};
ticks={[0,.3,.6,.9],[0,.5,1]}; limits={[-.1,1],[-.11,1.11]};
slots=[NaN,NaN,-1.5,-.5,NaN,.5,1.5];
H=7.55; left=1.22; gap=.28; axisW=(S.single-left-gap-.1)/2; bottom=.95; axisH=2.55; mid=.48;
f=paper_figure('Platform and mass sensitivity',S.single,H);
for col=1:2
    x0=left+(col-1)*(axisW+gap);
    upper=paper_axes(f,[x0,bottom+axisH+mid,axisW,axisH],S);
    lower=paper_axes(f,[x0,bottom,axisW,axisH],S);
    dodge=.075*min(diff(ticks{col})); handles=gobjects(0);
    for k=members{col}
        B=T(strcmp(T.study,studies{col}) & strcmp(T.policy,S.key{k}),:);
        levels=unique(B.level)'; x=levels+dodge*slots(k);
        means=arrayfun(@(z) mean(B.makespanS(abs(B.level-z)<1e-9)),levels);
        style={'LineStyle',S.line{k},'Marker',S.marker{k},'Color',S.color(k,:), ...
            'LineWidth',1.1,'MarkerSize',4.3,'MarkerFaceColor','w'};
        handles(end+1)=plot(upper,x,means,style{:},'DisplayName',S.label{k}); %#ok<AGROW>
        if k==3, continue; end
        average=zeros(size(levels)); half=average;
        for j=1:numel(levels)
            d=paired_reduction(T,studies{col},levels(j),S.key{k},'reactive');
            average(j)=mean(d); half(j)=1.96*std(d)/sqrt(numel(d));
        end
        errorbar(lower,x,average,half,style{:},'CapSize',2.5);
    end
    set([upper,lower],'XLim',limits{col},'XTick',ticks{col},'YGrid','on');
    set(upper,'YLim',[31,45],'YTick',32:4:44,'XTickLabel',{});
    set(lower,'YLim',[0,26],'YTick',0:5:25);
    xlabel(lower,names{col}); title(upper,heads{1,col}); title(lower,heads{2,col});
    if col==1
        ylabel(upper,'Mean makespan (s)'); ylabel(lower,'Paired reduction (%)');
    else
        set([upper,lower],'YTickLabel',{});
    end
end
top_legend(upper,handles,S,H,[0,S.single]);
save_figure(f,'sensitivity',c);
end

function resource_figure(T,S,c)
% Battery limits (a,b) and energy-model mismatch (c,d). A failed return
% certificate is a negative modeled margin, not a demonstrated depletion.
sel=[3,4,7]; H=6.0; bottom=.95; axisH=H-bottom-.98;
f=paper_figure('Resource limits and return certificates',S.double,H);
ax=paper_axes(f,[1.0,bottom,3.1,axisH],S); handles=gobjects(0);
for r=1:3
    k=sel(r); B=T(strcmp(T.study,'budget') & strcmp(T.policy,S.key{k}),:);
    levels=unique(B.level)';
    count=arrayfun(@(z) sum(B.completed(abs(B.level-z)<1e-9)),levels);
    handles(end+1)=plot(ax,levels+.012*(r-2),count,'LineStyle',S.line{k}, ...
        'Marker',S.marker{k},'Color',S.color(k,:),'LineWidth',1.1,'MarkerSize',4.3, ...
        'MarkerFaceColor','w','DisplayName',S.label{k}); %#ok<AGROW>
end
trials=numel(unique(B.seed));
set(ax,'XLim',[.33,1.07],'XTick',[.4,.65,1],'YLim',[0,trials+1],'YTick',0:5:trials,'YGrid','on');
xlabel(ax,'Battery scale, \it\zeta'); ylabel(ax,sprintf('Complete missions (of %d)',trials));
title(ax,'(a) Battery sweep');
top_legend(ax,handles,S,H,[0,9.4]);

ax=paper_axes(f,[6.0,bottom,2.75,axisH],S); lim=[-.03,.63];
set(ax,'YDir','reverse','YLim',[.4,3.6],'XLim',lim,'XTick',0:.2:.6,'XGrid','on','YColor','none');
scale=[2.75/diff(lim),axisH/3.2,.38];
for r=1:3
    k=sel(r); B=T(strcmp(T.study,'budget') & abs(T.level-.4)<1e-9 & strcmp(T.policy,S.key{k}),:);
    v=seed_values(B,S.key{k},'residualKg');
    strip_row(ax,v,r,S.color(k,:),scale); mean_marker(ax,mean(v),r,S.color(k,:),S);
end
row_labels(ax,S.label(sel),1:3,S,scale(1),3);
xlabel(ax,'Unserved demand (kg)'); title(ax,'(b) Residual demand, {\it\zeta}  = 0.4');

rows=[1,2,3,4.75,5.75,6.75]; band=[-.1,7.3];
outcomes=zeros(6,3); margins=cell(1,6);
for g=1:2
    for r=1:3
        k=sel(r); i=3*(g-1)+r;
        B=T(strcmp(T.study,'mismatch') & abs(T.level-(1+.2*(g-1)))<1e-9 & strcmp(T.policy,S.key{k}),:);
        valid=B.violatingRobots==0;
        outcomes(i,:)=[sum(B.plannedComplete & valid),sum(~B.plannedComplete & valid),sum(~valid)];
        assert(sum(outcomes(i,:))==height(B),'Mismatch categories must partition trials.');
        margins{i}=seed_values(B,S.key{k},'minimumReserveMarginJ');
    end
end
ax=paper_axes(f,[11.85,bottom,2.5,axisH],S);
manual_grid(ax,0:5:20,band,S);
bars=barh(ax,rows,outcomes,'stacked','BarWidth',.66,'EdgeColor','w','LineWidth',.5);
for j=1:3, bars(j).FaceColor=S.outcome(j,:); end
ink={'w',S.ink,'w'};
for i=1:6
    edges=[0,cumsum(outcomes(i,:))];
    for j=1:3
        if outcomes(i,j)>=2
            text(ax,mean(edges(j:j+1)),rows(i),num2str(outcomes(i,j)),'HorizontalAlignment','center', ...
                'FontName',S.font,'FontSize',S.small,'Color',ink{j});
        end
    end
end
set(ax,'YDir','reverse','YLim',band,'XLim',[0,trials],'XTick',0:5:trials,'YColor','none');
row_labels(ax,[S.label(sel),S.label(sel)],rows,S,2.5/trials,[3,6]);
heads={'{\it\kappa} = 1.0','{\it\kappa} = 1.2'};
for g=1:2
    text(ax,-1.62/(2.5/trials),rows(3*g-2)-.66,heads{g},'FontName',S.font,'FontSize',S.size, ...
        'FontWeight','bold','VerticalAlignment','middle','HorizontalAlignment','left');
end
xlabel(ax,'Missions'); title(ax,'(c) Mismatch outcome');
top_legend(ax,bars,S,H,[8.4,S.double],{'Complete, certified','Incomplete, certified','Certificate failed'});

lim=[-70,60]; ax=paper_axes(f,[14.75,bottom,3.3,axisH],S);
patch(ax,[lim(1),0,0,lim(1)],band([1,1,2,2]),[.99,.92,.92],'EdgeColor','none');
manual_grid(ax,-60:30:60,band,S);
plot(ax,[0,0],band,'-','Color',S.outcome(3,:),'LineWidth',.7);
scale=[3.3/diff(lim),axisH/diff(band),.4];
for i=1:6, k=sel(mod(i-1,3)+1); strip_row(ax,margins{i},rows(i),S.color(k,:),scale); end
text(ax,-35,.12,'Certificate fails','HorizontalAlignment','center','FontName',S.font, ...
    'FontSize',S.small,'FontAngle','italic','Color',S.outcome(3,:));
set(ax,'YDir','reverse','YLim',band,'XLim',lim,'XTick',-60:30:60,'YColor','none');
xlabel(ax,'Minimum return margin (J)'); title(ax,'(d) Actual-energy margin');
save_figure(f,'resource_outcomes',c);
end

function scaling_figure(T,S,c)
% Fixed search budgets: observed runtime (log scale) and paired makespan reduction.
sel=[3,4,7]; H=5.85; bottom=.95; axisH=H-bottom-.98;
names={'6/24','20/80','50/150'};
f=paper_figure('Computation and mission scaling',S.single,H);
lefts=[1.2,5.45]; widths=[3.25,3.3];
for panel=1:2
    ax=paper_axes(f,[lefts(panel),bottom,widths(panel),axisH],S); handles=gobjects(0);
    if panel==2, plot(ax,[.55,3.45],[0,0],S.line{3},'Color',S.color(3,:),'LineWidth',.9); end
    for r=1:3
        k=sel(r); if panel==2 && k==3, continue; end
        B=T(strcmp(T.study,'scaling') & strcmp(T.policy,S.key{k}),:);
        levels=unique(B.level)'; x=levels+.13*(r-2); means=zeros(size(levels));
        for j=1:numel(levels)
            if panel==1, v=seed_values(B(B.level==levels(j),:),S.key{k},'runtimeS');
            else, v=paired_reduction(T,'scaling',levels(j),S.key{k},'reactive'); end
            spread=linspace(-.04,.04,numel(v))'; means(j)=mean(v);
            scatter(ax,x(j)+spread,v,8,tint(S.color(k,:),.5),'filled', ...
                'MarkerEdgeColor',S.color(k,:),'LineWidth',.35);
        end
        handles(end+1)=plot(ax,x,means,'LineStyle',S.line{k},'Marker',S.marker{k}, ...
            'Color',S.color(k,:),'LineWidth',1.1,'MarkerSize',4.3,'MarkerFaceColor','w', ...
            'DisplayName',S.label{k}); %#ok<AGROW>
    end
    set(ax,'XLim',[.55,3.45],'XTick',1:3,'XTickLabel',names,'YGrid','on');
    xlabel(ax,'Robots/tasks');
    if panel==1
        set(ax,'YScale','log','YLim',[3e-4,20],'YTick',10.^(-3:1),'YMinorGrid','off');
        ylabel(ax,'Planning time (s)'); title(ax,'(a) Computation');
        legendAxes=ax; legendHandles=handles;
    else
        set(ax,'YLim',[-2,26],'YTick',0:5:25);
        ylabel(ax,'Paired reduction (%)'); title(ax,'(b) Makespan vs. reactive');
    end
end
top_legend(legendAxes,legendHandles,S,H,[0,S.single]);
save_figure(f,'scaling',c);
end

function route_figure(results,S,c)
% Supplementary view: complete routes of the first saved replicate.
P=results.examples.problem; names={'reactive','rollout_h2'}; titles={'Reactive','Rollout H2'};
f=paper_figure('Example routes - first saved replicate',S.double,9.5);
robotColors=[S.color([7,4,6,5],:); .65 .17 .24; .34 .71 .91];
if P.nRobots>size(robotColors,1), robotColors=lines(P.nRobots); end
for panel=1:2
    ax=paper_axes(f,[1.25+(panel-1)*9.1,.95,7.75,7.75],S);
    plot(ax,P.xy(:,1),P.xy(:,2),'.','Color',[.84,.86,.88],'MarkerSize',3);
    plan=results.examples.plans.(names{panel});
    for i=1:P.nRobots
        nodes=[P.depotNodes(i);P.taskNodes(plan.routes{i});P.depotNodes(i)]; walk=[];
        for k=1:numel(nodes)-1
            walk=[walk,shortestpath(P.graph,nodes(k),nodes(k+1))]; %#ok<AGROW>
        end
        plot(ax,P.xy(walk,1),P.xy(walk,2),'-','Color',robotColors(i,:),'LineWidth',1);
        plot(ax,P.xy(P.depotNodes(i),1),P.xy(P.depotNodes(i),2),'s','MarkerSize',6, ...
            'Color',robotColors(i,:),'MarkerFaceColor','w','LineWidth',1.2);
        text(ax,P.xy(P.depotNodes(i),1)+.45,P.xy(P.depotNodes(i),2)+.55,sprintf('R%d',i), ...
            'FontName',S.font,'FontSize',S.small,'Color',robotColors(i,:), ...
            'BackgroundColor','w','Margin',.5);
    end
    scatter(ax,P.xy(P.taskNodes,1),P.xy(P.taskNodes,2),8+110*P.demand,S.ink,'filled');
    daspect(ax,[1,1,1]); set(ax,'XLim',[0,21.5],'YLim',[0,21.5],'XTick',0:5:20,'YTick',0:5:20);
    xlabel(ax,'\itx\rm (m)'); ylabel(ax,'\ity\rm (m)');
    title(ax,sprintf('(%c) %s, makespan %.2f s',char('a'+panel-1),titles{panel},plan.objective(2)));
end
save_figure(f,'example_routes',c,false);
end

function exact_figure(E,S,c)
% Supplementary single-column view of the exhaustive two-robot reference.
n=numel(S.key); H=5.6; axisH=H-.95-.5; axisW=6.0; lim=[-3,57];
f=paper_figure('Exact-reference distribution',S.single,H);
ax=paper_axes(f,[2.05,.95,axisW,axisH],S);
set(ax,'YDir','reverse','YLim',[.42,n+.58],'XLim',lim,'XTick',0:10:50,'XGrid','on','YColor','none');
scale=[axisW/diff(lim),axisH/(n+.16),.36];
for k=1:n
    v=seed_values(E,S.key{k},'makespanGapPercent');
    strip_row(ax,v,k,S.color(k,:),scale); mean_marker(ax,mean(v),k,S.color(k,:),S);
end
row_labels(ax,S.label,1:n,S,scale(1),n);
xlabel(ax,'Gap to exact makespan (%)'); title(ax,'Exhaustive two-robot reference');
save_figure(f,'exact_gaps',c,false);
end

function v = seed_values(T,policy,field)
% Observations of one policy ordered by seed, so matched missions stay aligned.
B=T(strcmp(T.policy,policy),:); [~,order]=sort(B.seed); v=B.(field)(order);
end

function [d,win,tie,loss] = paired_reduction(T,study,level,policy,reference)
% Percentage makespan reduction of POLICY relative to REFERENCE on matched,
% jointly complete missions, as in paired_comparisons.
A=T(strcmp(T.study,study) & abs(T.level-level)<1e-9,:);
R=A(strcmp(A.policy,reference),:); P=A(strcmp(A.policy,policy),:);
[~,ir,ip]=intersect(R.seed,P.seed);
keep=R.completed(ir) & P.completed(ip);
r=R.makespanS(ir(keep)); p=P.makespanS(ip(keep));
d=100*(r-p)./r; win=sum(r-p>1e-6); loss=sum(p-r>1e-6); tie=numel(d)-win-loss;
end

function strip_row(ax,values,position,color,scale,vertical)
% Observations as a deterministic beeswarm; scale=[cm/value, cm/row, max offset].
if nargin<6, vertical=false; end
offset=swarm_offsets(values,scale(1),.108,scale(2),scale(3));
if vertical, x=position+offset; y=values; else, x=values; y=position+offset; end
scatter(ax,x,y,8.5,tint(color,.55),'filled','MarkerEdgeColor',color,'LineWidth',.35);
end

function offset = swarm_offsets(values,cmPerValue,diameter,cmPerRow,limit)
% Values stay exact; only the categorical coordinate moves to avoid overlap.
x=values(:)*cmPerValue; n=numel(x); y=zeros(n,1); placed=false(n,1);
[~,order]=sort(x);
for k=order'
    near=find(placed & abs(x-x(k))<diameter); candidates=0;
    for j=near'
        rise=sqrt(diameter^2-(x(j)-x(k))^2);
        candidates=[candidates;y(j)+rise;y(j)-rise]; %#ok<AGROW>
    end
    [~,rank]=sort(abs(candidates)); y(k)=max([y(near);0])+diameter;
    for r=rank'
        if all((x(near)-x(k)).^2+(y(near)-candidates(r)).^2>=(1-1e-6)*diameter^2)
            y(k)=candidates(r); break;
        end
    end
    placed(k)=true;
end
offset=y/cmPerRow;
if max(abs(offset))>limit, offset=offset*limit/max(abs(offset)); end
end

function mean_marker(ax,x,y,color,S)
plot(ax,x,y,'d','MarkerSize',5.5,'MarkerFaceColor',color,'MarkerEdgeColor',S.ink,'LineWidth',.5);
end

function row_labels(ax,labels,rows,S,cmPerValue,bold)
% Right-aligned row names just left of the plotting box.
x=ax.XLim(1)-.12/cmPerValue;
for k=1:numel(rows)
    weight='normal'; if ismember(k,bold), weight='bold'; end
    text(ax,x,rows(k),labels{k},'HorizontalAlignment','right','VerticalAlignment','middle', ...
        'FontName',S.font,'FontSize',S.size,'FontWeight',weight,'Color',S.ink);
end
end

function side_notes(ax,header,notes,rows,S,cmPerValue)
% Counts in a narrow column right of the plotting box, with a header above.
x=ax.XLim(2)+.14/cmPerValue; style={'FontName',S.font,'FontSize',S.small,'Color',S.muted};
text(ax,x,ax.YLim(1),header,'VerticalAlignment','bottom',style{:},'FontAngle','italic');
for k=1:numel(rows)
    text(ax,x,rows(k),notes{k},'VerticalAlignment','middle',style{:});
end
end

function manual_grid(ax,ticks,span,S)
% Grid drawn as data so that shaded regions and bars cannot hide it.
for t=ticks, plot(ax,[t,t],span,'-','Color',S.grid,'LineWidth',.5); end
end

function lg = top_legend(ax,handles,S,figureHeight,span,names)
% Horizontal legend centered over SPAN (cm) along the top edge of the figure.
if nargin<6, names={handles.DisplayName}; end
lg=legend(ax,handles,names,'Orientation','horizontal','Box','off','FontName',S.font, ...
    'FontSize',S.size,'IconColumnWidth',15,'AutoUpdate','off');
lg.Units='centimeters'; drawnow; p=lg.Position;
lg.Position=[mean(span)-p(3)/2,figureHeight-p(4)-.03,p(3),p(4)];
end

function color = tint(color,amount)
color=color+(1-color)*amount;
end

function f = paper_figure(name,width,height)
previous=findall(groot,'Type','figure','Name',name);
if ~isempty(previous), close(previous); end
f=figure('Name',name,'NumberTitle','off','Color','w','Visible','off', ...
    'Units','centimeters','Position',[2,2,width,height]);
end

function ax = paper_axes(f,position,S)
ax=axes(f,'Units','centimeters','Position',position);
set(ax,'FontName',S.font,'FontSize',S.size,'LineWidth',.5,'Box','off', ...
    'TickDir','out','TickLength',[.016,.016],'XColor',S.ink,'YColor',S.ink, ...
    'GridColor',S.grid,'GridAlpha',1,'LabelFontSizeMultiplier',1, ...
    'TitleFontSizeMultiplier',1,'TitleFontWeight','normal','TitleHorizontalAlignment','left');
hold(ax,'on');
end

function save_figure(f,name,c,keepOpen)
% 'Padding','figure' keeps the exported page exactly at the designed print size.
if nargin<4, keepOpen=true; end
stem=fullfile(c.outputDir,'figures',[name '_' c.mode]);
drawnow;
% Typeset negative tick values with a true minus sign instead of a hyphen.
for ax=findall(f,'Type','axes')'
    for ruler=[ax.XAxis,ax.YAxis]
        labels=ruler.TickLabels;
        if ~isempty(labels) && any(contains(labels,'-'))
            ruler.TickLabels=strrep(labels,'-',char(8722));
        end
    end
end
exportgraphics(f,[stem '.pdf'],'ContentType','vector','BackgroundColor','white','Padding','figure');
exportgraphics(f,[stem '.png'],'Resolution',c.figureResolution,'BackgroundColor','white','Padding','figure');
savefig(f,[stem '.fig']);
if c.showFigures && keepOpen, set(f,'Visible','on'); else, close(f); end
end
