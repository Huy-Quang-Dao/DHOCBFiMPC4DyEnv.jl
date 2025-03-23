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

xr = [3; 0.01; 0; 0];
ur = [0; 0; 1; 1];

umin = [-7; -5; -Inf; -Inf];
umax = [7; 5; Inf; Inf];
xmin = [-10; -10; -10; -10];
xmax = [ 10;  10;  10;  10];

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

Q = diagm([10, 10, 10 ,10])
QN = copy(Q)
R = Matrix{Float64}(I, 4, 4)
R[3,3] = 1000
R[4,4] = 1000

P = create_P(Q,QN,R,N)
q = create_q(xr,ur,Q,QN,R,N)

Ax = approximateAx(x_0, dt, N, nx)

Bu = approximateBu(x_0, dt, N, nx, n_obs)

Cx = approximateCxu(x_0, u0, dt, N, nx)

Aeq = hcat(Ax, Bu)
leq = vcat(-x0, -Cx)
ueq = copy(leq)

ucbf = Inf * ones(N, 1)
ucbf2 = Inf * ones(N-1, 1)

Aineq = sparse(Matrix(1.0I, (N+1)*nx + N*nu, (N+1)*nx + N*nu))
lineq = [repeat(xmin, N+1); repeat(umin, N)]
uineq = [repeat(xmax, N+1); repeat(umax, N)]


A = vcat(Aeq, Aineq, Acbf, A2cbf)
l = vec(vcat(leq, lineq, lcbf, lcbf2))
u = vec(vcat(ueq, uineq, ucbf, ucbf2))

# Create OSQP object
prob = OSQP.Model();

# Setup workspace
OSQP.setup!(prob; P=P, q=q, A=A, l=l, u=u);

# Solve problem
res = OSQP.solve!(prob);

# Check solver status
if !(res.info.status == :Solved)
     error("OSQP did not solve the problem!")
end