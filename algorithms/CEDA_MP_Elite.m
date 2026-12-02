classdef CEDA_MP_Elite < CEDA_MP_IncrementalBase
% <Multi-task> <Single-objective> <Constrained>
% CEDA-MP with cooperative elite offspring replacement.
methods
    function Algo = CEDA_MP_Elite(varargin)
        Algo = Algo@CEDA_MP_IncrementalBase(varargin{:});
    end
end
end
