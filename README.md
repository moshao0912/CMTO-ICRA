# CMTO-ICRA

MATLAB implementation of **Constrained Multitask Optimization via Intra- and Inter-task Cooperation with Resource Allocation**. The code runs on the MATLAB Multitask Optimization Platform (MToP). The CMT experiments compare the complete method, component additions to CEDA-MP, and component removals from CMTO-ICRA.

## Run an experiment

Use MATLAB R2025a with the Statistics and Machine Learning Toolbox and [MToP v1.11 at commit `cfa80be`](https://github.com/intLyc/MTO-Platform/tree/cfa80be1a0f90601fc1b806a2cea1e8855e8291e), which contains the CMT problems and CEDA-MP. Parallel runs also use the Parallel Computing Toolbox. The runner calls the platform's `MTO_CMD` entry point. The algorithm classes use the best-update flag from `Algorithm.Evaluation` and the replacement mask from `Selection_Tournament` as their second outputs.

From the root of this repository, set `platformRoot` to the folder containing `mto.m`. This example runs the complete method once on CMT1 at 10 dimensions.

```matlab
platformRoot = 'path/to/MTO';
outputFolder = fullfile(pwd,'results');
addpath(fullfile(pwd,'experiments'));
run_cmt("main", platformRoot, outputFolder, 10, 1, 1, false);
```

For a full comparison, use one of the following calls. Each evaluates CMT1–CMT9 at 10, 30 and 50 dimensions with 30 independent repetitions. The population size parameter is 100 and the evaluation budget is 2,000 × dimension per two-task problem, including initialization.

```matlab
run_cmt("incremental", platformRoot, outputFolder);
run_cmt("ablation",    platformRoot, outputFolder);
run_cmt("adaptive06",  platformRoot, outputFolder);
```

Each call saves native `MTOData` files grouped by study, problem and dimension. The runner uses matched seeds across algorithms. Repetition `r` of problem `p` at dimension `D` uses `20261122 + (p-1)*100000 + 1000*D + r`. These seeds reproduce the component-study schedule and provide repeatable new runs for the other studies. To retain independent batches, give each batch its own output folder.

## Algorithms

| Study | MATLAB class | Configuration |
|---|---|---|
| Main | `CMTO_ICRA` | Feedback-based branch selection, within-task elite mating and adaptive cross-task transfer. The transfer probability starts at 0.6. |
| Incremental baseline | `CEDA_MP` | Original CEDA-MP supplied by MToP. |
| Incremental | `CEDA_MP_Uniform` | Chooses either reproductive branch with probability 0.5. |
| Incremental | `CEDA_MP_RA` | Uses recent rewards to select the reproductive branch. Uniform and RA share the same offspring budget. |
| Incremental | `CEDA_MP_Elite` | Adds ten offspring from within-task elite mating to the two-branch schedule by replacing ten offspring before evaluation. |
| Incremental | `CEDA_MP_AdaptRMP` | Updates the relaxation branch's transfer probability from success feedback. Its default initial value is 0.15. The `adaptive06` study initializes the same variant at 0.6. |
| Ablation | `wo_Cooperation` | Disables cross-task transfer. |
| Ablation | `wo_Competition` | Fixes the reproductive branch probabilities at 0.5 each. |
| Ablation | `wo_AdaptRMP` | Fixes the transfer probability at 0.6 throughout the run. |
| Ablation | `wo_EliteInject` | Disables elite offspring injection. |
| Ablation | `wo_DualPopulation` | Uses a single population with the two constraint-handling strategies. |

The full method numbers the feasibility-priority population P1 and the relaxation population P2. The incremental CEDA-MP variants use the original CEDA-MP numbering, with P1 as the relaxation population.

The main defaults are α = 0.15, β = 0.2, ρ = 0.3, update step c = 0.3 and success threshold γ = 0.6. The MATLAB property for γ is `Theta`. `algorithms/` contains the algorithm classes, their shared bases and the domain-adaptation helper.

CMTO-ICRA builds on CEDA-MP and uses MToP operators and benchmark implementations. [CEDA paper](https://doi.org/10.1016/j.swevo.2024.101570) · [MToP paper](https://doi.org/10.1145/3812535)

## SOPM evaluators

The problem definitions and evaluation functions for the six single-objective SOPM tasks are in [`problems/SOPM/`](problems/SOPM/). They require MToP's `Problem` base class. See the directory README for path setup and the pinned MToP version.

## OPF problems

The five OPF problem classes and their IEEE network evaluators are in [`problems/OPF/`](problems/OPF/). They require MToP v1.11 and MATPOWER 8.1. See the directory README for path setup and the available problem classes.
