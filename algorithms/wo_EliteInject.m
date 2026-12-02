classdef wo_EliteInject < CMTO_ICRA_AblationBase
% <Multi-task> <Single-objective> <Constrained>
% CMTO-ICRA ablation: remove cooperative elite offspring injection.

methods
    function Algo = wo_EliteInject(varargin)
        Algo = Algo@CMTO_ICRA_AblationBase(varargin{:});
    end
end
end
