function run_cmt(study, platformRoot, outputFolder, dimensions, problems, repetitions, useParallel)
% Run one CMT study with MToP and save one native MAT file per problem and dimension.
arguments
    study (1,1) string {mustBeMember(study, ["main","incremental","ablation","adaptive06"])}
    platformRoot (1,1) string
    outputFolder (1,1) string
    dimensions (1,:) double {mustBeInteger,mustBePositive} = [10 30 50]
    problems (1,:) double {mustBeInteger,mustBeInRange(problems,1,9)} = 1:9
    repetitions (1,1) double {mustBeInteger,mustBePositive} = 30
    useParallel (1,1) logical = true
end
assert(isfile(fullfile(platformRoot,'mto.m')), 'platformRoot must be the MTO folder containing mto.m.');
addpath(genpath(platformRoot));
releaseRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(releaseRoot,'algorithms'), '-begin');
switch study
    case "main"
        algorithms = {CMTO_ICRA()};
    case "incremental"
        algorithms = {CEDA_MP(), CEDA_MP_Uniform(), CEDA_MP_RA(), ...
            CEDA_MP_Elite(), CEDA_MP_AdaptRMP()};
    case "ablation"
        algorithms = {CMTO_ICRA(), wo_Cooperation(), wo_Competition(), ...
            wo_AdaptRMP(), wo_EliteInject(), wo_DualPopulation()};
    case "adaptive06"
        adaptive = CEDA_MP_AdaptRMP();
        adaptive.RMP1 = 0.6;
        algorithms = {CEDA_MP(), adaptive};
end
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
for p = problems
    for D = dimensions
        problemName = sprintf('CMT%d',p);
        problem = feval(problemName);
        maxFE = 1000 * D * problem.T;
        problem.setParameter({'100',num2str(maxFE),num2str(D)});
        assert(all(problem.D == D) && problem.N == 100 && problem.maxFE == maxFE);
        firstSeed = 20261122 + (p-1)*100000 + 1000*D + 1;
        file = fullfile(outputFolder,sprintf('%s_%s_D%d_R%d.mat',study,problemName,D,repetitions));
        MTO_CMD(algorithms,{problem},repetitions,useParallel,50,false,char(file),firstSeed);
    end
end
end
