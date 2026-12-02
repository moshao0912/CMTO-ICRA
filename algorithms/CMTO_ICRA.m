classdef CMTO_ICRA < Algorithm
% <Multi-task> <Single-objective> <Constrained>
% CMTO-ICRA implementation for the experiments in Chapter 3.
% P1 uses strict feasibility-priority selection and standard reproduction.
% P2 uses epsilon-relaxation selection and adaptive DA-based transfer.
% Current-generation transfer parentage excludes intra-task elite injections.

%------------------------------- Reference --------------------------------
% @Article{Zhang2024CEDA,
%   author     = {Tingyu Zhang and Dongcheng Li and Yanchi Li and Wenyin Gong},
%   journal    = {Swarm and Evolutionary Computation},
%   title      = {Constrained Multitasking Optimization Via Co-Evolution and Domain Adaptation},
%   year       = {2024},
%   issn       = {2210-6502},
%   pages      = {101570},
%   volume     = {87},
%   doi        = {https://doi.org/10.1016/j.swevo.2024.101570},
% }
%--------------------------------------------------------------------------

%------------------------------- Copyright --------------------------------
% Copyright (c) Yanchi Li. You are free to use the MToP for research
% purposes. All publications which use this platform should acknowledge
% the use of "MToP" or "MTO-Platform" and cite as "Y. Li, W. Gong, F. Ming,
% T. Zhang, S. Li, and Q. Gu, MToP: A MATLAB Optimization Platform for
% Evolutionary Multitasking, 2023, arXiv:2312.08134"
%--------------------------------------------------------------------------

properties (SetAccess = private)
    EC_Top = 0.2
    EC_Tc = 0.8
    EC_Cp = 5
    MuC = 2
    MuM = 5
    RMP0 = 0.6
    RMP2 = 0
    Theta = 0.6 % Success-rate threshold gamma in the manuscript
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
    function Parameter = getParameter(Algo)
        Parameter = {'EC_Top', num2str(Algo.EC_Top), ...
                'EC_Tc', num2str(Algo.EC_Tc), ...
                'EC_Cp', num2str(Algo.EC_Cp), ...
            'RMP0: Initial RMP', num2str(Algo.RMP0), ...
                'RMP2', num2str(Algo.RMP2), ...
                'Theta', num2str(Algo.Theta), ...
                'C', num2str(Algo.C),...
                'Alpha: Proportion of Global and Population', num2str(Algo.Alpha), ...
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
        if Prob.T < 2
            error('CMTO_ICRA:InsufficientTasks', ...
                'CMTO-ICRA requires at least two tasks.');
        end
        if Prob.N < 10
            error('CMTO_ICRA:PopulationTooSmall', ...
                'The population size must be at least 10 for elite injection.');
        end
        if Algo.Rho <= 0 || Algo.Rho > 1
            error('CMTO_ICRA:InvalidEliteRatio', ...
                'Rho must satisfy 0 < Rho <= 1.');
        end

        % The FP branch is intentionally migration-free in CMTO-ICRA.
        if Algo.RMP2 ~= 0
            error('CMTO_ICRA:FixedRMP2', ...
                'RMP2 must remain zero because the P1 branch has no cross-task transfer.');
        end

        % Initialization
        population1 = Initialization(Algo, Prob, Individual);
        population2 = Initialization(Algo, Prob, Individual);

        RMP = Algo.RMP0 * ones(Prob.T, 1);
        Ep0 = zeros(1, Prob.T);
        HR = cell(1, Prob.T);
        HRIdx = cell(1, Prob.T);
        CHPro = cell(1, Prob.T);
        parents1 = cell(1, Prob.T);
        parents2 = cell(1, Prob.T);
        Algo.initializeMechanismLog(Prob);

        for t = 1:Prob.T
            % P2 is the relaxation population, so its initial CV
            % distribution determines the task-specific epsilon threshold.
            n = ceil(Algo.EC_Top * length(population2{t}));
            cv_temp = [population2{t}.CV];
            [~, idx] = sort(cv_temp);
            Ep0(t) = cv_temp(idx(n));


            % Initialize parameters of CCEF
            HR{t} = 0 * ones(Algo.CHNum, Algo.RH); % History Record
            HRIdx{t} = ones(1, Algo.CHNum);
            CHPro{t} = 1 / Algo.CHNum * ones(1, Algo.CHNum);
        end

        while Algo.notTerminated(Prob, population2)
            % Compute task-specific epsilon thresholds for parent selection.
            Ep = zeros(1, Prob.T);

            for t = 1:Prob.T
                if Algo.FE < Algo.EC_Tc * Prob.maxFE
                    Ep(t) = Ep0(t) * ((1 - Algo.FE / (Algo.EC_Tc * Prob.maxFE))^Algo.EC_Cp);
                else
                    Ep(t) = 0;
                end
                % P1: strict feasibility-priority selection.
                pool1 = TournamentSelection(2, Prob.N, ...
                    population1{t}.CVs, population1{t}.Objs);
                parents1{t} = population1{t}(pool1);

                % P2: epsilon-relaxation selection.
                CV = population2{t}.CVs;
                CV(CV <= Ep(t)) = 0;
                pool2 = TournamentSelection(2, Prob.N, CV, ...
                    population2{t}.Objs);
                parents2{t} = population2{t}(pool2);
            end
            % Match the original CEDA-MP epsilon reuse behavior for
            % environmental selection: the scalar left by the task loop is
            % the final task's epsilon and is shared across target tasks.
            sharedEp = Ep(end);
            for t = 1:Prob.T
                k = randi(Prob.T);
                while k == t
                    k = randi(Prob.T);
                end
                
                % Select a task to evolve
                if Algo.FE <= Algo.Beta * Prob.maxFE % Stage 1: Development
                    CHPro{t} = 1 / Algo.CHNum * ones(1, Algo.CHNum);
                else 
                    if sum(HR{t}, 'all') ~= 0
                        CHPro{t} = Algo.Pmin / Algo.CHNum + ...
                            (1 - Algo.Pmin) * sum(HR{t}, 2)' ./ sum(HR{t}, 'all');
                        CHPro{t} = CHPro{t} ./ sum(CHPro{t});
                      
                    else
                        CHPro{t} = 1 / Algo.CHNum * ones(1, Algo.CHNum);
                      
                        
                    end
                end
                ch_k = RouletteSelection(CHPro{t});
                offspringelite = Algo.Generationmix(population1{t}, ...
                    population2{t}, Ep(t));
                rmpBefore = RMP(t);
                successRate = NaN;
                transferSuccessRate = NaN;
                transferAttempts = 0;
                transferSuccesses = 0;

                if ch_k == 1
                    % Strategy 1: P1 uses FP and standard reproduction. RMP2
                    % is fixed to zero in the reported configuration.
                    offspring = Algo.Generation1(parents1{t});
                    injectIdx = randperm(numel(offspring), numel(offspringelite));
                    offspring(injectIdx) = offspringelite;

                    [offspring, reward_global] = Algo.Evaluation(offspring, Prob, t);
                    [~, reward_pop] = Selection_Tournament(population1{t}, offspring);
                else
                    % Strategy 2: P2 uses epsilon relaxation and adaptive
                    % DA-based parent replacement from another task's P2.
                    [offspring, flag] = Algo.Generation2(parents2{t}, ...
                        parents2{k}, RMP(t));
                    injectIdx = randperm(numel(offspring), numel(offspringelite));
                    offspring(injectIdx) = offspringelite;
                    % Intra-task elite offspring have no current cross-task parentage.
                    flag(injectIdx) = false;

                    [offspring, reward_global] = Algo.Evaluation(offspring, Prob, t);
                    [~, reward_pop] = Selection_Tournament(population2{t}, offspring);
                    replace = reward_pop;
                end

                % RMP is updated only after selecting the transfer-enabled P2 branch.
                if ch_k == 2
                    assert(numel(replace) == numel(offspring) && ...
                        numel(flag) == numel(offspring), ...
                        'CMTO_ICRA:TransferFlagSizeMismatch', ...
                        'Success and transfer flags must match the offspring count.');
                    replaceMask = logical(replace(:)');
                    flagMask = logical(flag(:)');
                    SR = sum(replaceMask) / length(population2{t});
                    successRate = SR;
                    transferAttempts = nnz(flagMask);
                    transferSuccesses = nnz(replaceMask & flagMask);
                    if transferAttempts > 0
                        transferSuccessRate = ...
                            transferSuccesses / transferAttempts;
                    end
                    if SR < Algo.Theta
                        oldRMP = RMP(t);
                        if ~any(flagMask)
                            RMP(t) = min(oldRMP + Algo.C * (1 - SR), 1);
                        else
                            TSR = nnz(replaceMask & flagMask) / nnz(flagMask);
                            if TSR > SR
                                RMP(t) = min(oldRMP + Algo.C * TSR, 1);
                            else
                                RMP(t) = max(oldRMP - Algo.C * (1 - TSR), 0);
                            end
                        end
                    end
                end

                Rb = reward_global;
                Rp = reward_pop;
                HR{t}(ch_k, HRIdx{t}(ch_k)) = Algo.Alpha * Rb + (1 - Algo.Alpha) * mean(Rp);
                HRIdx{t}(ch_k) = mod(HRIdx{t}(ch_k), Algo.RH) + 1;

                Algo.recordMechanismLog(t, ch_k, CHPro{t}, ...
                    rmpBefore, RMP(t), successRate, ...
                    transferSuccessRate, transferAttempts, ...
                    transferSuccesses, nnz(logical(reward_pop)), ...
                    reward_global, mean(reward_pop), ...
                    numel(offspringelite));

                % Selection
                population1{t} = Selection_Elit(population1{t}, offspring, 0);
                population2{t} = Selection_Elit(population2{t}, offspring, sharedEp);

            end
  
        end
    end

   function offspring = Generation1(Algo, population)
    
    % 确保生成与父代数量相同的子代
    N = length(population);
    offspring = population; % 初始化offspring
    for i = 1:ceil(N/2)
        p1 = i;
        p2 = i + floor(N/2);
        if p2 > N
            p2 = mod(p2-1, N) + 1;
        end
        
        % 交叉操作生成两个子代
        [dec1, dec2] = GA_Crossover(population(p1).Dec, population(p2).Dec, Algo.MuC);
        dec1 = GA_Mutation(dec1, Algo.MuM);
        dec2 = GA_Mutation(dec2, Algo.MuM);
        
        % 均匀交叉交换部分变量
        swap_idx = rand(size(dec1)) > 0.5;
        temp = dec1(swap_idx);
        dec1(swap_idx) = dec2(swap_idx);
        dec2(swap_idx) = temp;
        
        % 赋值给offspring
        offspring(p1).Dec = dec1;
        if p2 <= N
            offspring(p2).Dec = dec2;
        end
    end
    
    % 确保所有个体被处理
    for i = 1:N
        offspring(i).Dec = max(min(offspring(i).Dec, 1), 0);
    end
end

    function [offspring, flag] = Generation2(Algo, population, transpop, RMP)

        population_temp = population;
        if RMP > 0
            temp_Dec = CEDA_trans(transpop, population_temp, transpop.Decs);
            temp_Dec2 = CEDA_trans(population_temp, transpop, population.Decs);
        end
        parentTransfer = false(1, length(population));
        for i = 1:length(population)
            if rand() < RMP
                parentTransfer(i) = true;
                if rand() < 0.5
                    population(i).Dec = temp_Dec(randi(end), :);
                else
                    population(i).Dec = temp_Dec2(randi(end), :);
                end
            end
        end

       % 确保生成与父代数量相同的子代
    N = length(population);
    offspring = population; % 初始化offspring
    flag = false(1, N);
    for i = 1:ceil(N/2)
        p1 = i;
        p2 = i + floor(N/2);
        if p2 > N
            p2 = mod(p2-1, N) + 1;
        end
        
        % 交叉操作生成两个子代
        [dec1, dec2] = GA_Crossover(population(p1).Dec, population(p2).Dec, Algo.MuC);
        dec1 = GA_Mutation(dec1, Algo.MuM);
        dec2 = GA_Mutation(dec2, Algo.MuM);
        
        % 均匀交叉交换部分变量
        swap_idx = rand(size(dec1)) > 0.5;
        temp = dec1(swap_idx);
        dec1(swap_idx) = dec2(swap_idx);
        dec2(swap_idx) = temp;
        
        % 赋值给offspring
        % Both children are marked if either selected parent was replaced
        % by current-generation cross-task knowledge.
        hasTransfer = parentTransfer(p1) || parentTransfer(p2);
        offspring(p1).Dec = dec1;
        flag(p1) = hasTransfer;
        if p2 <= N
            offspring(p2).Dec = dec2;
            flag(p2) = hasTransfer;
        end
    end
    
    % 确保所有个体被处理
    for i = 1:N
        offspring(i).Dec = max(min(offspring(i).Dec, 1), 0);
    end
    end
    function offspring = Generationmix(Algo, population1, population2, Ep)
    % Rank P1 by strict FP and P2 by its current epsilon-relaxation rule.
    cv1 = population1.CVs;
    obj1 = population1.Objs;
    [~, rank1] = sortrows([cv1(:), obj1(:)], [1, 2]);

    cv2 = population2.CVs;
    obj2 = population2.Objs;
    cv2(cv2 <= Ep) = 0;
    [~, rank2] = sortrows([cv2(:), obj2(:)], [1, 2]);

    % 按照可配置比例提取每个种群的精英个体
    n1 = max(1, ceil(Algo.Rho * length(population1))); % 计算population1精英数量（向上取整）
    n2 = max(1, ceil(Algo.Rho * length(population2))); % 计算population2精英数量
    elite1 = population1(rank1(1:n1));           % 提取population1的精英
    elite2 = population2(rank2(1:n2));           % 提取population2的精英
    elite_pool = [elite1, elite2];               % 合并精英池

    % 生成十个合作子代个体
    offspring(1, 10) = Individual();
    for i = 1:5
        % 1. 随机选择两个不同的父代
        parent_indices = randperm(length(elite_pool), 2); % 随机选取两个索引
        parent1 = elite_pool(parent_indices(1));          % 父代1
        parent2 = elite_pool(parent_indices(2));          % 父代2
        
        % 2. 交叉操作（假设GA_Crossover生成两个子代）
        [dec1, dec2] = GA_Crossover(parent1.Dec, parent2.Dec, Algo.MuC); % 使用MuC=2
        
        % % 3. 变异操作（假设GA_Mutation处理变异）
        % dec1 = GA_Mutation(dec1, 5); % 使用MuM=5
        % dec2 = GA_Mutation(dec2, 5);
        % 
        % 4. 边界约束处理
        dec1 = max(min(dec1, 1), 0); % 限制在[0,1]范围内
        dec2 = max(min(dec2, 1), 0);
        
        % 5. 创建子代个体并添加到集合
        offspring(2 * i - 1).Dec = dec1;
        offspring(2 * i).Dec = dec2;
    end
    end

    function Result = getResult(Algo, Prob)
        Result = getResult@Algorithm(Algo, Prob);
        if Algo.EnableMechanismLog
            Result(1).MechanismLog = Algo.finalizeMechanismLog();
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
        fields = {'Iteration', 'FE', 'Task', 'Strategy', ...
            'StrategyProbP1', 'StrategyProbP2', 'RMPBefore', ...
            'RMPAfter', 'SR', 'TSR', 'TransferAttempts', ...
            'TransferSuccesses', 'AcceptedOffspring', ...
            'RewardGlobal', 'RewardPopulation', 'EliteInjected'};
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
        fields = {'Iteration', 'FE', 'Task', 'Strategy', ...
            'StrategyProbP1', 'StrategyProbP2', 'RMPBefore', ...
            'RMPAfter', 'SR', 'TSR', 'TransferAttempts', ...
            'TransferSuccesses', 'AcceptedOffspring', ...
            'RewardGlobal', 'RewardPopulation', 'EliteInjected'};
        for i = 1:numel(fields)
            Log.(fields{i}) = Log.(fields{i})(1:Log.Count);
        end
    end


end
end
