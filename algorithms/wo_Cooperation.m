classdef wo_Cooperation < CMTO_ICRA_AblationBase
% <Multi-task> <Single-objective> <Constrained>
% CMTO-ICRA ablation: disable all cross-task transfer in P2.

methods
    function Algo = wo_Cooperation(varargin)
        Algo = Algo@CMTO_ICRA_AblationBase(varargin{:});
    end
end
end
