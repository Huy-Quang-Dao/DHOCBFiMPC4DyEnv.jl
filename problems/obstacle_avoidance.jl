using LinearAlgebra
using Plots
using Kronecker
using SparseArrays
using OSQP
using LaTeXStrings
using DHOCBFiMPC4DyEnv ###

##
#--------------------------------------HOCBF-iMPC-4DyEnv------------------------------------------------
N = 24;   #Number of horizon 
dt = 0.1;
x0 = [-3.0; 0.0 ;0.0 ;0.0];
u0 = zeros(2, N);    # we may need to change this for a better warm-up start
u = zeros(2, N);

x_new = create_initial_states(point_robot,x0,u,dt,N)

A = linearized_point_robot_A(x0, dt)

B = linearized_point_robot_B(dt)
