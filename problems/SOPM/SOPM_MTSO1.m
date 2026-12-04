classdef SOPM_MTSO1 < Problem
% <Multi-task> <Single-objective> <Constrained>
% Single-objective Multitask Synchronous Optimal PWM

methods
    function Prob = SOPM_MTSO1(varargin)
        Prob = Prob@Problem(varargin);
        Prob.maxFE = 300 * 2000;
    end

    function setTasks(Prob)
        Prob.T = 3;
        Prob.M = [1, 1, 1]; % 修改为单目标
        Prob.D = [25, 25, 25];

        Prob.Fnc{1} = @(x)SOPM_3L_SO(x);
        Prob.Lb{1} = zeros(1, Prob.D(1));
        Prob.Ub{1} = 90 * ones(1, Prob.D(1));

        Prob.Fnc{2} = @(x)SOPM_5L_SO(x);
        Prob.Lb{2} = zeros(1, Prob.D(2));
        Prob.Ub{2} = 90 * ones(1, Prob.D(2));

        Prob.Fnc{3} = @(x)SOPM_7L_SO(x);
        Prob.Lb{3} = zeros(1, Prob.D(3));
        Prob.Ub{3} = 90 * ones(1, Prob.D(3));
    end
end
end

function [Obj, Con] = SOPM_3L_SO(x)
[f, g] = SOPM_Core(x, 0.32, (-ones(1, 25)).^(2:26));
% 单目标策略：谐波畸变 + 强力基波约束惩罚
Obj = f(:, 1) + 1000 * f(:, 2);
Con = g;
end

function [Obj, Con] = SOPM_5L_SO(x)
s = [1, -1, 1, 1, -1, 1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, 1, -1, -1, 1, -1, 1, 1, -1];
[f, g] = SOPM_Core(x, 0.32, s);
Obj = f(:, 1) + 1000 * f(:, 2);
Con = g;
end

function [Obj, Con] = SOPM_7L_SO(x)
s = [1, -1, 1, 1, 1, -1, -1, -1, 1, 1, -1, -1, 1, 1, 1, -1, -1, -1, 1, 1, -1, -1, 1, 1, 1];
[f, g] = SOPM_Core(x, 0.36, s);
Obj = f(:, 1) + 1000 * f(:, 2);
Con = g;
end

% 提取公共计算核心以保持代码整洁
function [f, g] = SOPM_Core(x, m, s)
k = [5, 7, 11, 13, 17, 19, 23, 25, 29, 31, 35, 37, 41, 43, 47, 49, 53, 55, 59, 61, 65, 67, 71, 73, 77, 79, 83, 85, 91, 95, 97];
n_pop = size(x, 1);
f = zeros(n_pop, 2);

for i = 1:n_pop
    su2 = zeros(1, length(k));
    for j = 1:length(k)
        su2(j) = sum(s .* cos(k(j) .* x(i, :) * pi / 180));
    end
    f(i, 1) = (sum(su2.^2 ./ k.^4))^0.5 / (sum(1 ./ k.^4))^0.5;
end
f(:, 2) = (sum(repmat(s, n_pop, 1) .* cos(x * pi / 180), 2) - m).^2;

% 约束：保持开关角度升序排列
g = zeros(n_pop, size(x, 2) - 1);
for i = 1:size(x, 2) - 1
    g(:, i) = x(:, i) - x(:, i + 1) +1e-6;
end
g(g < 0) = 0;
end
