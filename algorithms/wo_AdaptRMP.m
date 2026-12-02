classdef wo_AdaptRMP < CMTO_ICRA_AblationBase
% <Multi-task> <Single-objective> <Constrained>
% CMTO-ICRA ablation: keep P2 transfer probability fixed at RMP0.

methods
    function Algo = wo_AdaptRMP(varargin)
        Algo = Algo@CMTO_ICRA_AblationBase(varargin{:});
    end
end
end
