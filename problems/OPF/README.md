# OPF problem definitions and evaluators

This directory contains the five two-task OPF problem classes and the evaluator files used in the engineering study.

- `OPF_MTSO1.m` to `OPF_MTSO5.m` define the five objective pairs.
- `IEEE_30_SO.m` and `IEEE_57_SO.m` evaluate the IEEE 30-bus and IEEE 57-bus tasks.
- `Case_IEEE_30.m` and `Case_IEEE_57.m` provide the fixed MATPOWER case data.

The evaluators require MATLAB, MToP v1.11, and MATPOWER 8.1. Add the platform, MATPOWER, and this repository to the MATLAB path before constructing an OPF problem:

```matlab
addpath(genpath('path/to/MTO'))
addpath(genpath('path/to/CMTO-ICRA'))
problem = OPF_MTSO1();
```

The five classes use the IEEE 30-bus task with 24 decision variables and the IEEE 57-bus task with 33 decision variables. Each class contains the variable bounds, network-specific objective selection, operating constraints, and its task evaluator.
