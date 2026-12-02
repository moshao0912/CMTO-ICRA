classdef wo_Competition < CMTO_ICRA_AblationBase
% <Multi-task> <Single-objective> <Constrained>
% CMTO-ICRA ablation: use fixed uniform P1/P2 resource allocation.

methods
    function Algo = wo_Competition(varargin)
        Algo = Algo@CMTO_ICRA_AblationBase(varargin{:});
    end
end
end
