classdef CEDA_MP_AdaptRMP < CEDA_MP_IncrementalBase
% <Multi-task> <Single-objective> <Constrained>
% CEDA-MP with adaptive transfer in the relaxation branch.
methods
    function Algo = CEDA_MP_AdaptRMP(varargin)
        Algo = Algo@CEDA_MP_IncrementalBase(varargin{:});
    end
end
end
