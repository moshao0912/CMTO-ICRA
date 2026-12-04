classdef SOPM_MTSO2 < Problem
% <Multi-task> <Single-objective> <Constrained>

% Single-objective Multitask Synchronous Optimal Pulse-width Modulation
% [9, 11, 13]-level Inverters

methods
    function Prob = SOPM_MTSO2(varargin)
        Prob = Prob@Problem(varargin);
        Prob.maxFE = 300 * 2000;
    end

    function setTasks(Prob)
        Prob.T = 3;
        % 设定为单目标
        Prob.M = [1, 1, 1];
        Prob.D = [30, 30, 30];

        Prob.Fnc{1} = @(x)SOPM_9L_SO(x);
        Prob.Lb{1} = zeros(1, Prob.D(1));
        Prob.Ub{1} = 90 * ones(1, Prob.D(1));

        Prob.Fnc{2} = @(x)SOPM_11L_SO(x);
        Prob.Lb{2} = zeros(1, Prob.D(2));
        Prob.Ub{2} = 90 * ones(1, Prob.D(2));

        Prob.Fnc{3} = @(x)SOPM_13L_SO(x);
        Prob.Lb{3} = zeros(1, Prob.D(3));
        Prob.Ub{3} = 90 * ones(1, Prob.D(3));
    end
end
end

function [Obj, Con] = SOPM_9L_SO(x)
m = 0.32;
s = [1, 1, 1, 1, -1, 1, -1, -1, -1, 1, -1, -1, 1, 1, 1, 1, -1, 1, -1, -1, -1, 1, -1, -1, 1, 1, 1, 1, -1, 1];
[f, g] = SOPM_Core_Compute(x, m, s);
% 惩罚项权重设为 10^3，确保基波偏差优先被最小化
Obj = f(:, 1) + 1000 * f(:, 2);
Con = g;
end

function [Obj, Con] = SOPM_11L_SO(x)
m = 0.3333;
s = [1, -1, 1, 1, 1, -1, -1, -1, 1, 1, 1, 1, -1, -1, 1, -1, -1, -1, 1, 1, 1, 1, -1, 1, 1, -1, -1, 1, -1, -1];
[f, g] = SOPM_Core_Compute(x, m, s);
Obj = f(:, 1) + 1000 * f(:, 2);
Con = g;
end

function [Obj, Con] = SOPM_13L_SO(x)
m = 0.32;
s = [1, 1, 1, -1, 1, -1, 1, -1, 1, 1, 1, 1, -1, -1, -1, -1, 1, -1, 1, -1, 1, 1, 1, 1, -1, -1, -1, 1, -1, 1];
[f, g] = SOPM_Core_Compute(x, m, s);
Obj = f(:, 1) + 1000 * f(:, 2);
Con = g;
end

%% 计算核心函数 (矢量化处理以提高计算效率)
function [f, g] = SOPM_Core_Compute(x, m, s)
k = [5, 7, 11, 13, 17, 19, 23, 25, 29, 31, 35, 37, 41, 43, 47, 49, 53, 55, 59, 61, 65, 67, 71, 73, 77, 79, 83, 85, 91, 95, 97];
[N, D] = size(x);

% f1: Weighted Harmonic Distortion (WHD)
% 矢量化计算加速
x_rad = x * pi / 180;
su = zeros(N, 1);
for j = 1:length(k)
    su2 = sum(repmat(s, N, 1) .* cos(k(j) .* x_rad), 2);
    su = su + su2.^2 ./ k(j).^4;
end
f(:, 1) = (su).^0.5 ./ (sum(1 ./ k.^4)).^0.5;

% f2: Fundamental Voltage Deviation
f(:, 2) = (sum(repmat(s, N, 1) .* cos(x_rad), 2) - m).^2;

% Constraints: 开关角单调递增约束
g = zeros(N, D - 1);
for i = 1:D - 1
    g(:, i) = x(:, i) - x(:, i + 1) +1e-6;
end
g(g < 0) = 0;
end
