classdef (Abstract) CEDA_MP_IncrementalBase < Algorithm
% Controlled CEDA-MP component experiments. P1: epsilon; P2: strict FP.
% Based on CEDA_MP (Zhang et al., Swarm Evol. Comput. 87, 101570, 2024).
% Preserve the original CEDA-MP/MToP attribution when publishing results.
properties
    EC_Top = 0.2
    EC_Tc = 0.8
    EC_Cp = 5
    MuC = 2
    MuM = 5
    RMP1 = 0.15
    RMP2 = 0
    Alpha = 0.15
    Beta = 0.2
    Pmin = 0.1
    RH = 10
    Rho = 0.3
    EliteCount = 10
    Theta = 0.6
    C = 0.3
    EnableMechanismLog = false
end
properties (SetAccess = private)
    MechanismLog = struct()
end
methods
    function Algo = CEDA_MP_IncrementalBase(varargin)
        Algo = Algo@Algorithm(varargin{:});
    end
    function names = parameterNames(~)
        names = {'EC_Top','EC_Tc','EC_Cp','MuC','MuM','RMP1','RMP2', ...
            'Alpha','Beta','Pmin','RH','Rho','EliteCount','Theta','C', ...
            'EnableMechanismLog'};
    end
    function Parameter = getParameter(Algo)
        names = Algo.parameterNames();
        Parameter = cell(1, 2*numel(names));
        for i = 1:numel(names)
            Parameter{2*i-1} = names{i};
            Parameter{2*i} = num2str(Algo.(names{i}));
        end
    end
    function setParameter(Algo, Parameter)
        names = Algo.parameterNames();
        assert(numel(Parameter)==numel(names), 'Incorrect parameter count.');
        for i = 1:numel(names)
            Algo.(names{i}) = str2double(Parameter{i});
        end
    end
    function run(Algo, Prob)
        mode = class(Algo);
        single = any(strcmp(mode, {'CEDA_MP_RA','CEDA_MP_Uniform'}));
        adaptive = strcmp(mode, 'CEDA_MP_RA');
        elite = strcmp(mode, 'CEDA_MP_Elite');
        adaptRMP = strcmp(mode, 'CEDA_MP_AdaptRMP');
        assert(Prob.T>=2 && Prob.N>=2 && mod(Prob.N,2)==0, ...
            'Use at least two tasks and an even population size.');
        assert(~Prob.ReEvalBest && all(Prob.M==1), ...
            'These controlled experiments require deterministic single-objective tasks.');
        assert(Prob.maxFE>=2*Prob.T*Prob.N && ...
            mod(Prob.maxFE-2*Prob.T*Prob.N, Prob.T*Prob.N)==0, ...
            'Budget must equal initialization plus whole generations of K*N evaluations.');
        validateattributes(Algo.EC_Top, {'numeric'}, {'scalar','>',0,'<=',1});
        validateattributes(Algo.EC_Tc, {'numeric'}, {'scalar','>=',0,'<=',1});
        validateattributes(Algo.EC_Cp, {'numeric'}, {'scalar','positive','finite'});
        validateattributes(Algo.RH, {'numeric'}, {'scalar','integer','positive'});
        validateattributes(Algo.Rho, {'numeric'}, {'scalar','>',0,'<=',1});
        validateattributes(Algo.EliteCount, {'numeric'}, ...
            {'scalar','integer','nonnegative','<=',Prob.N});
        assert(mod(Algo.EliteCount,2)==0, 'EliteCount must be even.');
        values = [Algo.RMP1 Algo.RMP2 Algo.Alpha Algo.Beta Algo.Pmin Algo.Theta Algo.C];
        assert(all(isfinite(values) & values>=0 & values<=1), ...
            'Probabilities, weights, thresholds and update step must be in [0,1].');
        assert(Algo.RMP2==0, 'Keep the FP branch migration-free in this experiment family.');

        P1 = Initialization(Algo, Prob, Individual);
        P2 = Initialization(Algo, Prob, Individual);
        N = Prob.N; h = N/2; K = Prob.T;
        initial = zeros(1,K); RMP = Algo.RMP1*ones(1,K);
        history = zeros(2,Algo.RH,K); cursor = ones(K,2);
        pool1 = cell(1,K); pool2 = cell(1,K);
        for t = 1:K
            cv = sort(P1{t}.CVs);
            initial(t) = cv(ceil(Algo.EC_Top*N));
        end
        columns = {'FE','Task','Strategy','ProbP1','ProbP2','RMPBefore', ...
            'RMPAfter','SR','TSR','MarkedOffspring','RewardGlobal','RewardPopulation', ...
            'OffspringCount','FeasibleOffspring','BestCV','BestObj','DASeconds', ...
            'ReproductionSeconds','EvaluationSeconds','SelectionSeconds'};
        logData = zeros(0,numel(columns)); row = 0;
        if Algo.EnableMechanismLog
            logData = nan((Prob.maxFE-Algo.FE)/N,numel(columns));
        end
        Algo.MechanismLog = struct();
        while Algo.notTerminated(Prob,P2)
            epsilon = zeros(1,K);
            for t = 1:K
                if Algo.FE < Algo.EC_Tc*Prob.maxFE
                    epsilon(t) = initial(t)*(1-Algo.FE/(Algo.EC_Tc*Prob.maxFE))^Algo.EC_Cp;
                end
                cv = P1{t}.CVs; cv(cv<epsilon(t)) = 0;
                pool1{t} = TournamentSelection(2,N,cv,P1{t}.Objs);
                pool2{t} = TournamentSelection(2,N,P2{t}.CVs,P2{t}.Objs);
            end
            for t = 1:K
                k = randi(K);
                while k==t, k=randi(K); end
                probabilities = [0.5 0.5]; strategy = 0;
                if adaptive && Algo.FE>Algo.Beta*Prob.maxFE
                    rewards = sum(history(:,:,t),2)';
                    if sum(rewards)>0
                        probabilities = Algo.Pmin/2 + (1-Algo.Pmin)*rewards/sum(rewards);
                    end
                end
                before = RMP(t);
                if single
                    strategy = RouletteSelection(probabilities);
                    if strategy==1
                        pop=P1{t}; pool=pool1{t}; source=P1{k}(pool1{k}); rate=RMP(t);
                    else
                        pop=P2{t}; pool=pool2{t}; source=P2{k}(pool2{k}); rate=Algo.RMP2;
                    end
                    % Two CEDA half-batches preserve one retained child per pair.
                    [a,fa,da,ra] = Algo.generateHalf(pop,pool,source,rate);
                    [b,fb,db,rb] = Algo.generateHalf(pop,pool,source,rate);
                else
                    [a,fa,da,ra] = Algo.generateHalf(P1{t},pool1{t},P1{k}(pool1{k}),RMP(t));
                    [b,fb,db,rb] = Algo.generateHalf(P2{t},pool2{t},P2{k}(pool2{k}),Algo.RMP2);
                end
                offspring=[a,b]; flags=[fa,fb];
                extraTime=0;
                if elite && Algo.EliteCount>0
                    if Algo.EnableMechanismLog, clockElite=tic; end
                    injected=Algo.eliteOffspring(P1{t},P2{t},epsilon(end));
                    positions=randperm(N,Algo.EliteCount);
                    offspring(positions)=injected; flags(positions)=false;
                    if Algo.EnableMechanismLog, extraTime=toc(clockElite); end
                end
                if Algo.EnableMechanismLog, clockEval=tic; end
                [offspring,globalReward]=Algo.Evaluation(offspring,Prob,t);
                evalTime=0;
                if Algo.EnableMechanismLog, evalTime=toc(clockEval); end
                SR=NaN; TSR=NaN; Rp=NaN;
                if single
                    [~,accepted]=Selection_Tournament(pop,offspring);
                    Rp=mean(accepted);
                    if adaptive
                        history(strategy,cursor(t,strategy),t)=Algo.Alpha*globalReward+(1-Algo.Alpha)*Rp;
                        cursor(t,strategy)=mod(cursor(t,strategy),Algo.RH)+1;
                    end
                end
                if adaptRMP
                    % Only P1's half-batch controls its RMP. Same-index FP reference.
                    [~,accepted]=Selection_Tournament(P1{t}(1:h),offspring(1:h));
                    accepted=logical(accepted(:)'); marked=flags(1:h);
                    SR=mean(accepted);
                    if any(marked), TSR=mean(accepted(marked)); end
                    if SR<Algo.Theta
                        if ~any(marked)
                            RMP(t)=min(1,before+Algo.C*(1-SR));
                        elseif TSR>SR
                            RMP(t)=min(1,before+Algo.C*TSR);
                        else
                            RMP(t)=max(0,before-Algo.C*(1-TSR));
                        end
                    end
                end
                if Algo.EnableMechanismLog, clockSelect=tic; end
                % Match the original CEDA_MP implementation exactly: its
                % generation-wide scalar Ep is left at the final task's
                % value before the environmental-selection loop begins.
                sharedOriginalEpsilon=epsilon(end);
                P1{t}=Selection_Elit(P1{t},offspring,sharedOriginalEpsilon);
                P2{t}=Selection_Elit(P2{t},offspring,0);
                if Algo.EnableMechanismLog
                    selectionTime=toc(clockSelect); row=row+1;
                    logData(row,:)=[Algo.FE,t,strategy,probabilities,before,RMP(t), ...
                        SR,TSR,nnz(flags),globalReward,Rp,numel(offspring), ...
                        nnz(offspring.CVs<=0),Algo.Best{t}.CV,Algo.Best{t}.Obj, ...
                        da+db,ra+rb+extraTime,evalTime,selectionTime];
                end
            end
        end
        if Algo.EnableMechanismLog
            Algo.MechanismLog=struct('Columns',{columns},'Data',logData(1:row,:), ...
                'Algorithm',class(Algo),'Population1','epsilon','Population2','FP');
        end
    end
    function Result = getResult(Algo,Prob)
        Result=getResult@Algorithm(Algo,Prob);
        if Algo.EnableMechanismLog, Result(1).MechanismLog=Algo.MechanismLog; end
    end
end
methods (Access = protected)
    function [offspring,flag,daTime,reproductionTime] = generateHalf(Algo,pop,pool,source,rate)
        parents=pop(pool); original=parents;
        daTime=0; reproductionTime=0;
        if Algo.EnableMechanismLog, clockDA=tic; end
        % Deliberately preserve CEDA's unconditional bidirectional mapping.
        mapped1=CEDA_trans(source,original,source.Decs);
        mapped2=CEDA_trans(original,source,original.Decs);
        if Algo.EnableMechanismLog, daTime=toc(clockDA); clockReproduction=tic; end
        transferred=false(1,numel(parents));
        for i=1:numel(parents)
            if rand()<rate
                transferred(i)=true;
                if rand()<0.5, parents(i).Dec=mapped1(randi(end),:);
                else, parents(i).Dec=mapped2(randi(end),:); end
            end
        end
        h=numel(parents)/2; offspring=parents(1:h); flag=false(1,h);
        for i=1:h
            j=i+h;
            [child,other]=GA_Crossover(parents(i).Dec,parents(j).Dec,Algo.MuC);
            child=GA_Mutation(child,Algo.MuM); other=GA_Mutation(other,Algo.MuM);
            swap=rand(1,numel(child))>=0.5; child(swap)=other(swap);
            offspring(i).Dec=BoundaryClip(child);
            flag(i)=transferred(i)||transferred(j);
        end
        if Algo.EnableMechanismLog, reproductionTime=toc(clockReproduction); end
    end
    function offspring=eliteOffspring(Algo,P1,P2,epsilon)
        % Keep P1's elite ranking consistent with original CEDA's shared Ep.
        cv=P1.CVs; cv(cv<=epsilon)=0;
        [~,r1]=sortrows([cv,P1.Objs],[1 2]);
        [~,r2]=sortrows([P2.CVs,P2.Objs],[1 2]);
        count=max(1,ceil(Algo.Rho*numel(P1)));
        pool=[P1(r1(1:count)),P2(r2(1:count))];
        offspring(1,Algo.EliteCount)=Individual();
        for i=1:Algo.EliteCount/2
            ids=randperm(numel(pool),2);
            [a,b]=GA_Crossover(pool(ids(1)).Dec,pool(ids(2)).Dec,Algo.MuC);
            offspring(2*i-1).Dec=BoundaryClip(a);
            offspring(2*i).Dec=BoundaryClip(b);
        end
    end
end
end
