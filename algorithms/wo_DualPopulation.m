classdef wo_DualPopulation < CMTO_ICRA_AblationBase
% <Multi-task> <Single-objective> <Constrained>
% CMTO-ICRA ablation: share one population between the P1/P2 handlers.

methods
    function Algo = wo_DualPopulation(varargin)
        Algo = Algo@CMTO_ICRA_AblationBase(varargin{:});
    end
end
end
