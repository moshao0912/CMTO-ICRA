# SOPM evaluators

This directory contains the two single-objective multitask problem evaluators used for the SOPM study.

- SOPM_MTSO1.m defines the 3-, 5-, and 7-level inverter tasks.
- SOPM_MTSO2.m defines the 9-, 11-, and 13-level inverter tasks.

The problem classes use the MToP Problem base class and standard population and evaluation interfaces. Add this directory and an MToP v1.11 installation to the MATLAB path, then instantiate SOPM_MTSO1 or SOPM_MTSO2.

The current platform reference is the official MToP v1.11 release snapshot at commit [cfa80be](https://github.com/intLyc/MTO-Platform/tree/cfa80be1a0f90601fc1b806a2cea1e8855e8291e).

Each class defines three single-objective tasks, their switching-angle bounds, modulation indices, sign sequences, harmonic-distortion objective, fundamental-voltage penalty, and angle-ordering constraints.
