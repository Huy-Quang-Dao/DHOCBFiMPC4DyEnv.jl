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
n_obs = 1;
xo = 0;
yo = 0;
r = 1;
o_ob = zeros(2,N+1);
gamma1 = 4;
gamma2 = 4;

x_0 = create_initial_states(point_robot,x0,u,dt,N)

A = linearized_point_robot_A(x0, dt)

B = linearized_point_robot_B(dt)

B_bar = create_Bbar(n_obs,dt)

nx, nu = size(B_bar);
abc = tangentline(x_0,o_ob,r)
Acbf = hocbf1(abc, nx, nu,1, dt, gamma1, x0)
lcbf = lhocbf1(abc)
A2cbf = hocbf2(abc, nx, nu,1, dt, gamma1, gamma2, x0)
lcbf2 = lhocbf2(abc, dt, gamma1, gamma2)

