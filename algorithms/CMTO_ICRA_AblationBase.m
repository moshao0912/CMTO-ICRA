classdef (Abstract) CMTO_ICRA_AblationBase < Algorithm
% Shared implementation for Chapter 3 CMTO-ICRA ablation variants.

properties (SetAccess = private)
    EC_Top = 0.2
    EC_Tc = 0.8
    EC_Cp = 5
    MuC = 2
    MuM = 5
    RMP0 = 0.6
    RMP2 = 0
    Theta = 0.6
    C = 0.3
    Alpha = 0.15
    RH = 10
    CHNum = 2
    Beta = 0.2
    Pmin = 0.1
    Rho = 0.3
    EnableMechanismLog = false
    MechanismLog = struct()
    MechanismLogCount = 0
end

methods
    function Algo = CMTO_ICRA_AblationBase(name)
        Algo = Algo@Algorithm();
        if nargin > 0 && ~isempty(name)
            Algo.Name = char(name);
        end
    end

    function Parameter = getParameter(Algo)
        Parameter = {'EC_Top', num2str(Algo.EC_Top), ...
            'EC_Tc', num2str(Algo.EC_Tc), ...
            'EC_Cp', num2str(Algo.EC_Cp), ...
            'RMP0: Initial RMP', num2str(Algo.RMP0), ...
            'RMP2', num2str(Algo.RMP2), ...
            'Theta', num2str(Algo.Theta), ...
            'C', num2str(Algo.C), ...
            'Alpha: Proportion of Global and Population', ...
            num2str(Algo.Alpha), ...
            'Beta: Competing Start Stage', num2str(Algo.Beta), ...
            'Pmin: Mininum Selection Probability', num2str(Algo.Pmin), ...
            'RH: Record History', num2str(Algo.RH), ...
            'Rho: Elite Selection Ratio', num2str(Algo.Rho), ...
            'Enable Mechanism Log (0/1)', ...
            num2str(Algo.EnableMechanismLog)};
    end

    function Algo = setParameter(Algo, Parameter)
        i = 1;
        Algo.EC_Top = str2double(Parameter{i}); i = i + 1;
        Algo.EC_Tc = str2double(Parameter{i}); i = i + 1;
        Algo.EC_Cp = str2double(Parameter{i}); i = i + 1;
        Algo.RMP0 = str2double(Parameter{i}); i = i + 1;
        Algo.RMP2 = str2double(Parameter{i}); i = i + 1;
        Algo.Theta = str2double(Parameter{i}); i = i + 1;
        Algo.C = str2double(Parameter{i}); i = i + 1;
        Algo.Alpha = str2double(Parameter{i}); i = i + 1;
        Algo.Beta = str2double(Parameter{i}); i = i + 1;
        Algo.Pmin = str2double(Parameter{i}); i = i + 1;
        Algo.RH = str2double(Parameter{i}); i = i + 1;
        Algo.Rho = str2double(Parameter{i}); i = i + 1;
        Algo.EnableMechanismLog = logical(str2double(Parameter{i}));
    end

    function run(Algo, Prob)
        cfg = Algo.getVariantConfig();
        Algo.validateConfiguration(Prob);
        if cfg.DualPopulation
            Algo.runDualPopulation(Prob, cfg);
        else
            Algo.runSinglePopulation(Prob, cfg);
        end
    end

    function Result = getResult(Algo, Prob)
        Result = getResult@Algorithm(Algo, Prob);
        if Algo.EnableMechanismLog
            Result(1).MechanismLog = Algo.finalizeMechanismLog();
        end
    end
end

methods (Access = private)
    function cfg = getVariantConfig(Algo)
        cfg = struct('DualPopulation', true, ...
            'AdaptiveCompetition', true, ...
            'EnableTransfer', true, ...
            'AdaptRMP', true, ...
            'EliteInject', true);
        switch class(Algo)
            case 'wo_Cooperation'
                cfg.EnableTransfer = false;
                cfg.AdaptRMP = false;
            case 'wo_Competition'
                cfg.AdaptiveCompetition = false;
            case 'wo_AdaptRMP'
                cfg.AdaptRMP = false;
            case 'wo_EliteInject'
                cfg.EliteInject = false;
            case 'wo_DualPopulation'
                cfg.DualPopulation = false;
            otherwise
                error('CMTO_ICRA_AblationBase:UnknownVariant', ...
                    'Unsupported ablation class: %s.', class(Algo));
        end
    end

    function validateConfiguration(Algo, Prob)
        if Prob.T < 2
            error('CMTO_ICRA_AblationBase:InsufficientTasks', ...
                'CMTO-ICRA ablations require at least two tasks.');
        end
        if Prob.N < 10
            error('CMTO_ICRA_AblationBase:PopulationTooSmall', ...
                'The population size must be at least 10.');
        end
        if Algo.Rho <= 0 || Algo.Rho > 1
            error('CMTO_ICRA_AblationBase:InvalidEliteRatio', ...
                'Rho must satisfy 0 < Rho <= 1.');
        end
        if Algo.RMP2 ~= 0
            error('CMTO_ICRA_AblationBase:FixedRMP2', ...
                'RMP2 must remain zero because P1 has no transfer.');
        end
    end

    function runDualPopulation(Algo, Prob, cfg)
        population1 = Initialization(Algo, Prob, Individual);
        population2 = Initialization(Algo, Prob, Individual);
        Algo.initializeMechanismLog(Prob);

        RMP = Algo.RMP0 * ones(Prob.T, 1);
        if ~cfg.EnableTransfer
            RMP(:) = 0;
        end
        Ep0 = zeros(1, Prob.T);
        HR = cell(1, Prob.T);
        HRIdx = cell(1, Prob.T);
        CHPro = cell(1, Prob.T);
        parents1 = cell(1, Prob.T);
        parents2 = cell(1, Prob.T);

        for t = 1:Prob.T
            Ep0(t) = Algo.initialEpsilon(population2{t});
            HR{t} = zeros(Algo.CHNum, Algo.RH);
            HRIdx{t} = ones(1, Algo.CHNum);
            CHPro{t} = ones(1, Algo.CHNum) / Algo.CHNum;
        end

        while Algo.notTerminated(Prob, population2)
            [Ep, parents1, parents2] = Algo.freezeParents( ...
                Prob, population1, population2, ...
                Ep0, parents1, parents2);
            % Match CMTO-ICRA's original CEDA-compatible epsilon reuse:
            % mating uses task-specific Ep, environmental P2 selection uses
            % the final task's Ep for the whole task loop.
            sharedEp = Ep(end);

            for t = 1:Prob.T
                sourceTask = Algo.selectSourceTask(Prob.T, t);
                CHPro{t} = Algo.strategyProbabilities(HR{t}, Prob, ...
                    cfg.AdaptiveCompetition);
                strategy = RouletteSelection(CHPro{t});
                rmpBefore = RMP(t);
                successRate = NaN;
                transferSuccessRate = NaN;
                transferAttempts = 0;
                transferSuccesses = 0;

                if cfg.EliteInject
                    eliteOffspring = Algo.Generationmix(population1{t}, ...
                        population2{t}, Ep(t));
                else
                    eliteOffspring = [];
                end

                if strategy == 1
                    offspring = Algo.Generation1(parents1{t});
                    if cfg.EliteInject
                        offspring = Algo.injectElite(offspring, ...
                            eliteOffspring);
                    end
                    [offspring, rewardGlobal] = Algo.Evaluation( ...
                        offspring, Prob, t);
                    [~, rewardPop] = Selection_Tournament( ...
                        population1{t}, offspring);
                else
                    transferRate = RMP(t);
                    if ~cfg.EnableTransfer
                        transferRate = 0;
                    end
                    [offspring, transferFlag] = Algo.Generation2( ...
                        parents2{t}, parents2{sourceTask}, transferRate);
                    if cfg.EliteInject
                        [offspring, injectIdx] = Algo.injectElite( ...
                            offspring, eliteOffspring);
                        transferFlag(injectIdx) = false;
                    end
                    [offspring, rewardGlobal] = Algo.Evaluation( ...
                        offspring, Prob, t);
                    [~, rewardPop] = Selection_Tournament( ...
                        population2{t}, offspring);
                    [successRate, transferSuccessRate, ...
                        transferAttempts, transferSuccesses] = ...
                        Algo.calculateTransferMetrics(rewardPop, ...
                        transferFlag, length(population2{t}));
                    if cfg.EnableTransfer && cfg.AdaptRMP
                        RMP(t) = Algo.updateRMP(RMP(t), successRate, ...
                            transferSuccessRate, transferAttempts);
                    end
                end

                HR{t}(strategy, HRIdx{t}(strategy)) = ...
                    Algo.Alpha * rewardGlobal + ...
                    (1 - Algo.Alpha) * mean(rewardPop);
                HRIdx{t}(strategy) = mod(HRIdx{t}(strategy), ...
                    Algo.RH) + 1;

                Algo.recordMechanismLog(t, strategy, CHPro{t}, ...
                    rmpBefore, RMP(t), successRate, ...
                    transferSuccessRate, transferAttempts, ...
                    transferSuccesses, nnz(logical(rewardPop)), ...
                    rewardGlobal, mean(rewardPop), ...
                    numel(eliteOffspring));

                population1{t} = Selection_Elit(population1{t}, ...
                    offspring, 0);
                population2{t} = Selection_Elit(population2{t}, ...
                    offspring, sharedEp);
            end
        end
    end

    function runSinglePopulation(Algo, Prob, cfg)
        population = Initialization(Algo, Prob, Individual);
        Algo.initializeMechanismLog(Prob);
        RMP = Algo.RMP0 * ones(Prob.T, 1);
        Ep0 = zeros(1, Prob.T);
        HR = cell(1, Prob.T);
        HRIdx = cell(1, Prob.T);
        parents1 = cell(1, Prob.T);
        parents2 = cell(1, Prob.T);

        for t = 1:Prob.T
            Ep0(t) = Algo.initialEpsilon(population{t});
            HR{t} = zeros(Algo.CHNum, Algo.RH);
            HRIdx{t} = ones(1, Algo.CHNum);
        end

        while Algo.notTerminated(Prob, population)
            Ep = zeros(1, Prob.T);
            for t = 1:Prob.T
                Ep(t) = Algo.currentEpsilon(Prob, Ep0(t));
                strictPool = TournamentSelection(2, Prob.N, ...
                    population{t}.CVs, population{t}.Objs);
                parents1{t} = population{t}(strictPool);
                relaxedCV = population{t}.CVs;
                relaxedCV(relaxedCV <= Ep(t)) = 0;
                relaxedPool = TournamentSelection(2, Prob.N, ...
                    relaxedCV, population{t}.Objs);
                parents2{t} = population{t}(relaxedPool);
            end
            sharedEp = Ep(end);

            for t = 1:Prob.T
                sourceTask = Algo.selectSourceTask(Prob.T, t);
                probabilities = Algo.strategyProbabilities(HR{t}, ...
                    Prob, cfg.AdaptiveCompetition);
                strategy = RouletteSelection(probabilities);
                rmpBefore = RMP(t);
                successRate = NaN;
                transferSuccessRate = NaN;
                transferAttempts = 0;
                transferSuccesses = 0;

                if strategy == 1
                    offspring = Algo.Generation1(parents1{t});
                    transferFlag = false(1, numel(offspring));
                else
                    [offspring, transferFlag] = Algo.Generation2( ...
                        parents2{t}, parents2{sourceTask}, RMP(t));
                end

                eliteOffspring = Algo.GenerationSingleElite( ...
                    population{t}, Ep(t), strategy);
                [offspring, injectIdx] = Algo.injectElite( ...
                    offspring, eliteOffspring);
                transferFlag(injectIdx) = false;

                [offspring, rewardGlobal] = Algo.Evaluation( ...
                    offspring, Prob, t);
                [~, rewardPop] = Selection_Tournament( ...
                    population{t}, offspring);
                if strategy == 2
                    [successRate, transferSuccessRate, ...
                        transferAttempts, transferSuccesses] = ...
                        Algo.calculateTransferMetrics(rewardPop, ...
                        transferFlag, length(population{t}));
                    RMP(t) = Algo.updateRMP(RMP(t), successRate, ...
                        transferSuccessRate, transferAttempts);
                end

                HR{t}(strategy, HRIdx{t}(strategy)) = ...
                    Algo.Alpha * rewardGlobal + ...
                    (1 - Algo.Alpha) * mean(rewardPop);
                HRIdx{t}(strategy) = mod(HRIdx{t}(strategy), ...
                    Algo.RH) + 1;

                Algo.recordMechanismLog(t, strategy, probabilities, ...
                    rmpBefore, RMP(t), successRate, ...
                    transferSuccessRate, transferAttempts, ...
                    transferSuccesses, nnz(logical(rewardPop)), ...
                    rewardGlobal, mean(rewardPop), ...
                    numel(eliteOffspring));

                if strategy == 1
                    selectionEpsilon = 0;
                else
                    selectionEpsilon = sharedEp;
                end
                population{t} = Selection_Elit(population{t}, ...
                    offspring, selectionEpsilon);
            end
        end
    end

    function [Ep, parents1, parents2] = freezeParents(Algo, Prob, ...
            population1, population2, ...
            Ep0, parents1, parents2)
        Ep = zeros(1, Prob.T);
        for t = 1:Prob.T
            Ep(t) = Algo.currentEpsilon(Prob, Ep0(t));
            pool1 = TournamentSelection(2, Prob.N, ...
                population1{t}.CVs, population1{t}.Objs);
            parents1{t} = population1{t}(pool1);
            relaxedCV = population2{t}.CVs;
            relaxedCV(relaxedCV <= Ep(t)) = 0;
            pool2 = TournamentSelection(2, Prob.N, relaxedCV, ...
                population2{t}.Objs);
            parents2{t} = population2{t}(pool2);
        end
    end

    function Ep0 = initialEpsilon(Algo, population)
        count = ceil(Algo.EC_Top * length(population));
        sortedCV = sort([population.CV]);
        Ep0 = sortedCV(count);
    end

    function Ep = currentEpsilon(Algo, Prob, Ep0)
        if Algo.FE < Algo.EC_Tc * Prob.maxFE
            ratio = 1 - Algo.FE / (Algo.EC_Tc * Prob.maxFE);
            Ep = Ep0 * ratio^Algo.EC_Cp;
        else
            Ep = 0;
        end
    end

    function sourceTask = selectSourceTask(~, taskCount, targetTask)
        sourceTask = randi(taskCount);
        while sourceTask == targetTask
            sourceTask = randi(taskCount);
        end
    end

    function probabilities = strategyProbabilities(Algo, history, Prob, ...
            adaptive)
        probabilities = ones(1, Algo.CHNum) / Algo.CHNum;
        if ~adaptive || Algo.FE <= Algo.Beta * Prob.maxFE
            return;
        end
        totalReward = sum(history, 'all');
        if totalReward ~= 0
            probabilities = Algo.Pmin / Algo.CHNum + ...
                (1 - Algo.Pmin) * sum(history, 2)' / totalReward;
            probabilities = probabilities / sum(probabilities);
        end
    end

    function [successRate, transferSuccessRate, transferAttempts, ...
            transferSuccesses] = calculateTransferMetrics(~, replace, ...
            flag, populationSize)
        assert(numel(replace) == numel(flag), ...
            'CMTO_ICRA_AblationBase:TransferFlagSizeMismatch', ...
            'Success and transfer flags must have the same length.');
        replaceMask = logical(replace(:)');
        flagMask = logical(flag(:)');
        successRate = sum(replaceMask) / populationSize;
        transferAttempts = nnz(flagMask);
        transferSuccesses = nnz(replaceMask & flagMask);
        if transferAttempts > 0
            transferSuccessRate = transferSuccesses / transferAttempts;
        else
            transferSuccessRate = NaN;
        end
    end

    function updatedRMP = updateRMP(Algo, currentRMP, successRate, ...
            transferSuccessRate, transferAttempts)
        updatedRMP = currentRMP;
        if successRate >= Algo.Theta
            return;
        end
        if transferAttempts == 0
            updatedRMP = min(currentRMP + ...
                Algo.C * (1 - successRate), 1);
            return;
        end
        if transferSuccessRate > successRate
            updatedRMP = min(currentRMP + ...
                Algo.C * transferSuccessRate, 1);
        else
            updatedRMP = max(currentRMP - ...
                Algo.C * (1 - transferSuccessRate), 0);
        end
    end

    function [offspring, injectIdx] = injectElite(~, offspring, elite)
        injectIdx = randperm(numel(offspring), numel(elite));
        offspring(injectIdx) = elite;
    end

    function offspring = Generation1(Algo, population)
        offspring = Algo.reproduce(population);
    end

    function [offspring, flag] = Generation2(Algo, population, ...
            transferPopulation, RMP)
        if RMP > 0
            mappedSource = CEDA_trans(transferPopulation, population, ...
                transferPopulation.Decs);
            mappedTarget = CEDA_trans(population, transferPopulation, ...
                population.Decs);
        end
        parentTransfer = false(1, length(population));
        for i = 1:length(population)
            if rand() < RMP
                parentTransfer(i) = true;
                if rand() < 0.5
                    population(i).Dec = mappedSource(randi(end), :);
                else
                    population(i).Dec = mappedTarget(randi(end), :);
                end
            end
        end
        [offspring, flag] = Algo.reproduce(population, parentTransfer);
    end

    function [offspring, flag] = reproduce(Algo, population, ...
            parentTransfer)
        if nargin < 3
            parentTransfer = false(1, length(population));
        end
        count = length(population);
        offspring = population;
        flag = false(1, count);
        for i = 1:ceil(count / 2)
            p1 = i;
            p2 = i + floor(count / 2);
            if p2 > count
                p2 = mod(p2 - 1, count) + 1;
            end
            [dec1, dec2] = GA_Crossover(population(p1).Dec, ...
                population(p2).Dec, Algo.MuC);
            dec1 = GA_Mutation(dec1, Algo.MuM);
            dec2 = GA_Mutation(dec2, Algo.MuM);
            swapIdx = rand(size(dec1)) > 0.5;
            temp = dec1(swapIdx);
            dec1(swapIdx) = dec2(swapIdx);
            dec2(swapIdx) = temp;
            hasTransfer = parentTransfer(p1) || parentTransfer(p2);
            offspring(p1).Dec = dec1;
            flag(p1) = hasTransfer;
            if p2 <= count
                offspring(p2).Dec = dec2;
                flag(p2) = hasTransfer;
            end
        end
        for i = 1:count
            offspring(i).Dec = max(min(offspring(i).Dec, 1), 0);
        end
    end

    function offspring = Generationmix(Algo, population1, population2, Ep)
        rank1 = Algo.rankPopulation(population1, 0);
        rank2 = Algo.rankPopulation(population2, Ep);
        count1 = max(1, ceil(Algo.Rho * length(population1)));
        count2 = max(1, ceil(Algo.Rho * length(population2)));
        elitePool = [population1(rank1(1:count1)), ...
            population2(rank2(1:count2))];
        offspring = Algo.generateEliteOffspring(elitePool);
    end

    function offspring = GenerationSingleElite(Algo, population, Ep, strategy)
        if strategy == 1
            rank = Algo.rankPopulation(population, 0);
        else
            rank = Algo.rankPopulation(population, Ep);
        end
        count = max(2, ceil(Algo.Rho * length(population)));
        elitePool = population(rank(1:count));
        offspring = Algo.generateEliteOffspring(elitePool);
    end

    function rank = rankPopulation(~, population, Ep)
        CV = population.CVs;
        CV(CV <= Ep) = 0;
        objectives = population.Objs;
        [~, rank] = sortrows([CV(:), objectives(:)], [1, 2]);
    end

    function offspring = generateEliteOffspring(Algo, elitePool)
        offspring(1, 10) = Individual();
        for i = 1:5
            parentIdx = randperm(length(elitePool), 2);
            [dec1, dec2] = GA_Crossover( ...
                elitePool(parentIdx(1)).Dec, ...
                elitePool(parentIdx(2)).Dec, Algo.MuC);
            offspring(2 * i - 1).Dec = max(min(dec1, 1), 0);
            offspring(2 * i).Dec = max(min(dec2, 1), 0);
        end
    end

    function initializeMechanismLog(Algo, Prob)
        Algo.MechanismLogCount = 0;
        Algo.MechanismLog = struct();
        if ~Algo.EnableMechanismLog
            return;
        end
        maxRows = ceil(max(0, Prob.maxFE - Algo.FE) / ...
            max(1, Prob.N)) + Prob.T;
        Algo.MechanismLog.SchemaVersion = 'cmto-icra-log-v1';
        Algo.MechanismLog.Algorithm = class(Algo);
        fields = Algo.mechanismLogFields();
        for i = 1:numel(fields)
            Algo.MechanismLog.(fields{i}) = nan(maxRows, 1);
        end
    end

    function recordMechanismLog(Algo, task, strategy, probabilities, ...
            rmpBefore, rmpAfter, successRate, transferSuccessRate, ...
            transferAttempts, transferSuccesses, acceptedOffspring, ...
            rewardGlobal, rewardPopulation, eliteInjected)
        if ~Algo.EnableMechanismLog
            return;
        end
        row = Algo.MechanismLogCount + 1;
        Algo.MechanismLogCount = row;
        Algo.MechanismLog.Iteration(row) = Algo.Gen - 1;
        Algo.MechanismLog.FE(row) = Algo.FE;
        Algo.MechanismLog.Task(row) = task;
        Algo.MechanismLog.Strategy(row) = strategy;
        Algo.MechanismLog.StrategyProbP1(row) = probabilities(1);
        Algo.MechanismLog.StrategyProbP2(row) = probabilities(2);
        Algo.MechanismLog.RMPBefore(row) = rmpBefore;
        Algo.MechanismLog.RMPAfter(row) = rmpAfter;
        Algo.MechanismLog.SR(row) = successRate;
        Algo.MechanismLog.TSR(row) = transferSuccessRate;
        Algo.MechanismLog.TransferAttempts(row) = transferAttempts;
        Algo.MechanismLog.TransferSuccesses(row) = transferSuccesses;
        Algo.MechanismLog.AcceptedOffspring(row) = acceptedOffspring;
        Algo.MechanismLog.RewardGlobal(row) = rewardGlobal;
        Algo.MechanismLog.RewardPopulation(row) = rewardPopulation;
        Algo.MechanismLog.EliteInjected(row) = eliteInjected;
    end

    function Log = finalizeMechanismLog(Algo)
        Log = Algo.MechanismLog;
        Log.Count = Algo.MechanismLogCount;
        fields = Algo.mechanismLogFields();
        for i = 1:numel(fields)
            Log.(fields{i}) = Log.(fields{i})(1:Log.Count);
        end
    end

    function fields = mechanismLogFields(~)
        fields = {'Iteration', 'FE', 'Task', 'Strategy', ...
            'StrategyProbP1', 'StrategyProbP2', 'RMPBefore', ...
            'RMPAfter', 'SR', 'TSR', 'TransferAttempts', ...
            'TransferSuccesses', 'AcceptedOffspring', ...
            'RewardGlobal', 'RewardPopulation', 'EliteInjected'};
    end
end
end
