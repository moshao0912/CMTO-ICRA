classdef CEDA_MP_Uniform < CEDA_MP_IncrementalBase
% <Multi-task> <Single-objective> <Constrained>
% Fixed equal-probability branch selection matched to RA.
methods
    function Algo = CEDA_MP_Uniform(varargin)
        Algo = Algo@CEDA_MP_IncrementalBase(varargin{:});
    end
end
end
