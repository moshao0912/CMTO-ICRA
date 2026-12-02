classdef CEDA_MP_RA < CEDA_MP_IncrementalBase
% <Multi-task> <Single-objective> <Constrained>
% Adaptive selection of one reproductive branch per task.
methods
    function Algo = CEDA_MP_RA(varargin)
        Algo = Algo@CEDA_MP_IncrementalBase(varargin{:});
    end
end
end
