# DHOCBFiMPC4DyEnv

<!-- [![Build Status](https://github.com/Huy-Quang-Dao/DHOCBFiMPC4DyEnv.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/Huy-Quang-Dao/DHOCBFiMPC4DyEnv.jl/actions/workflows/CI.yml?query=branch%3Amaster)
[![Coverage](https://codecov.io/gh/Huy-Quang-Dao/DHOCBFiMPC4DyEnv.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/Huy-Quang-Dao/DHOCBFiMPC4DyEnv.jl) -->
Implementation of the iMPC-DHOCBF, an algorithm for obstacle avoidance using Discrete High-order Control Barrier Functions (DHOCBFs). DHOCBFiMPC4DyEnv uses iterative Model Predictive Control (iMPC) with a Quadratic Programming (QP) framework and can solve problems using QP solvers. 


## Installation
To install DHOCBFiMPC4DyEnv.jl, run the following from the Julia REPL:
```julia
Pkg.add("DHOCBFiMPC4DyEnv")
```

## Examples
Notebooks with more detailed examples can be found [here](https://github.com/Huy-Quang-Dao/DHOCBFiMPC4DyEnv.jl/blob/master/problems/PointRobot/obstacle_avoidance.jl)