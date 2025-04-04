using LinearAlgebra
using Plots
using Kronecker
using SparseArrays
using OSQP
using LaTeXStrings
using DHOCBFiMPC4DyEnv ###

##
#--------------------------------------HOCBF-iMPC-4DyEnv------------------------------------------------

# Setup
N = 24;   #Number of horizon 
dt = 0.1; 
global x0 = [-3.0; 0.0 ;0.0 ;0.0]; # Initial state
u0 = zeros(2, N);    # we may need to change this for a better warm-up start
n_obs = 1; # 1 obstacle
xo = 0;  
yo = 0; 
r = 1; 
o_ob = zeros(2,N+1); # obstacle's state
gamma1 = 4;
gamma2 = 4;
K1 = 1000; # Maximum iteration times, jmax
nsim = 50; # Total time steps

# Final
xr = [3; 0.01; 0; 0]; 
ur = [0; 0; 1; 1];

# State and Input Constraint 
umin = [-7; -5; -Inf; -Inf];
umax = [7; 5; Inf; Inf];
xmin = [-10; -10; -10; -10];
xmax = [ 10;  10;  10;  10];

# 
Q = diagm([10, 10, 10 ,10])
QN = copy(Q)
R = Matrix{Float64}(I, 4, 4)
R[3,3] = 1000
R[4,4] = 1000

# create x_0
global x_0 = create_initial_states(point_robot,x0,u0,dt,N)

A = linearized_point_robot_A(x0, dt)
B = linearized_point_robot_B(dt)
B_bar = create_Bbar(n_obs,dt)
nx, nu = size(B_bar);

# Create HOCBF contraint 
abc = tangentline(x_0,o_ob,r)
Acbf = hocbf1(abc, nx, nu,1, dt, gamma1, x0)
lcbf = lhocbf1(abc)
A2cbf = hocbf2(abc, nx, nu,1, dt, gamma1, gamma2, x0)
lcbf2 = lhocbf2(abc, dt, gamma1, gamma2)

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

# - input and state constraints
Aineq = sparse(Matrix(1.0I, (N+1)*nx + N*nu, (N+1)*nx + N*nu))
lineq = [repeat(xmin, N+1); repeat(umin, N)]
uineq = [repeat(xmax, N+1); repeat(umax, N)]

# - OSQP constraints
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

impc = zeros(nx, nsim + 1); # point_robot's state 
impc[:, 1] = x0; # initial state

global ctrlx = res.x[1:(N+1)*nx];
global ctrlu = res.x[(N+1)*nx+1:(N+1)*nx+N*nu];

## iteration 1
for j = 1 : (K1-1)
    global storagex = copy(ctrlx);
    global storageu = copy(ctrlu);
    global x_0 = trans(x0, ctrlx, nx, N+1);
    u_0 = transu(ctrlu, nu, N);
    # Create HOCBF contraint 
    local abc = tangentline(x_0,o_ob,r);
    local Acbf = hocbf1(abc, nx, nu,1, dt, gamma1, x0);
    local lcbf = lhocbf1(abc);
    local ucbf = Inf * ones(N, 1);
    local A2cbf = hocbf2(abc, nx, nu,1, dt, gamma1, gamma2, x0);
    local lcbf2 = lhocbf2(abc, dt, gamma1, gamma2);
    local ucbf2 = Inf * ones(N-1, 1);

    local P = create_P(Q,QN,R,N);
    local q = create_q(xr,ur,Q,QN,R,N);

    local Ax = approximateAx(x_0, dt, N, nx);
    local Bu = approximateBu(x_0, dt, N, nx, n_obs);
    local Cx = approximateCxu(x_0, u_0, dt, N, nx);
    local Aeq = hcat(Ax, Bu);
    local leq = vcat(-x0, -Cx);
    local ueq = copy(leq);

    # - input and state constraints
    local Aineq = sparse(Matrix(1.0I, (N+1)*nx + N*nu, (N+1)*nx + N*nu));
    local lineq = [repeat(xmin, N+1); repeat(umin, N)];
    local uineq = [repeat(xmax, N+1); repeat(umax, N)];

    # - OSQP constraints
    local A = vcat(Aeq, Aineq, Acbf, A2cbf);#Highest order mcbf=2
    local l = vec(vcat(leq, lineq, lcbf, lcbf2));
    local u = vec(vcat(ueq, uineq, ucbf, ucbf2));
    # Create OSQP object
    local prob = OSQP.Model();

    # Setup workspace
    OSQP.setup!(prob; P=P, q=q, A=A, l=l, u=u);

    # Solve problem
    local res = OSQP.solve!(prob);

    # Check solver status
    if !(res.info.status == :Solved)
        error("OSQP did not solve the problem!")
    end
 
    global ctrlx = res.x[1:(N+1)*nx];
    global ctrlu = res.x[(N+1)*nx+1:(N+1)*nx+N*nu];
    local testx = (storagex - ctrlx)'*(storagex - ctrlx);
    local testu = (storageu - ctrlu)'*(storageu - ctrlu);
    local test = (testx)/(storagex'*storagex);
    if (test)^(0.5)<=10^(-2)&& (testx/((N+1)*nx))^(0.5)<=10^(-4)#Convergence criterion
      break
    end
end # Move for the first step
ctrl = ctrlu[1:nu];
# global x0 = [dt*x0[4]*cos(x0[3])+x0[1];dt*x0[4]*sin(x0[3])+x0[2];dt*ctrl[1]+x0[3];dt*ctrl[2]+x0[4]];
global x0 = point_robot(x0,ctrl,dt);
ctrlu = rewrite(ctrlu, nu, N);
x_0 = newinit(point_robot,x0, ctrlu, nx, nu, N, dt);
u_0 = transu(ctrlu, nu, N);
impc[:, 2] = copy(x0);
storagex = copy(ctrlx);
storageu = copy(ctrlu);


##
for i = 1 : (nsim-1)
    for j = 1 : K1
    global abc = tangentline(x_0,o_ob,r);
    global Acbf = hocbf1(abc, nx, nu,1, dt, gamma1, x0);
    global lcbf = lhocbf1(abc);
    global ucbf = Inf * ones(N, 1);
    global A2cbf = hocbf2(abc, nx, nu,1, dt, gamma1, gamma2, x0);
    global lcbf2 = lhocbf2(abc, dt, gamma1, gamma2);
    global ucbf2 = Inf * ones(N-1, 1);

    local P = create_P(Q,QN,R,N);
    local q = create_q(xr,ur,Q,QN,R,N);

    global Ax = approximateAx(x_0, dt, N, nx);
    global Bu = approximateBu(x_0, dt, N, nx, n_obs);
    global Cx = approximateCxu(x_0, u_0, dt, N, nx);
    global Aeq = hcat(Ax, Bu);
    global leq = vcat(-x0, -Cx);
    global ueq = copy(leq);

     # - input and state constraints
     global Aineq = sparse(Matrix(1.0I, (N+1)*nx + N*nu, (N+1)*nx + N*nu));
     global lineq = [repeat(xmin, N+1); repeat(umin, N)];
     global uineq = [repeat(xmax, N+1); repeat(umax, N)];
 
     # - OSQP constraints
     global A = vcat(Aeq, Aineq, Acbf, A2cbf);#Highest order mcbf=2
     global l = vec(vcat(leq, lineq, lcbf, lcbf2));
     global u = vec(vcat(ueq, uineq, ucbf, ucbf2));
 
     # Create OSQP object
     local prob = OSQP.Model();
 
     # Setup workspace
     OSQP.setup!(prob; P=P, q=q, A=A, l=l, u=u);
 
     # Solve problem
     global res = OSQP.solve!(prob);
 
     # Check solver status
     if !(res.info.status == :Solved)
         error("OSQP did not solve the problem!")
     end
 
 
     global ctrlx = res.x[1:(N+1)*nx];
     global ctrlu = res.x[(N+1)*nx+1:(N+1)*nx+N*nu];
     
     global x0 = ctrlx[1:nx];
     global x_0 = trans(x0, ctrlx, nx, N+1);
     global u_0 = transu(ctrlu, nu, N);
     local  testx = (storagex - ctrlx)'*(storagex - ctrlx);
     local testu = (storageu - ctrlu)'*(storageu - ctrlu);
     local test = (testx)/(storagex'*storagex);
     if (test)^(0.5)<=10^(-2)&& (testx/((N+1)*nx))^(0.5)<=10^(-4)#Convergence criterion
       break
     end
     global storagex = copy(ctrlx);
     global storageu = copy(ctrlu);
    end
    global ctrl = ctrlu[1:nu];
#     global x0 = [dt*x0[4]*cos(x0[3])+x0[1];dt*x0[4]*sin(x0[3])+x0[2];dt*ctrl[1]+x0[3];dt*ctrl[2]+x0[4]];
    global x0 = point_robot(x0,ctrl,dt);
    global ctrlu = rewrite(ctrlu, nu, N);
    global x_0 = newinit(point_robot,x0, ctrlu, nx, nu, N, dt);
    global u_0 = transu(ctrlu, nu, N);
    global impc[:, i+2] = copy(x0);
 end



## Plot

# Data
theta_o = 0:0.01:2*pi
x_o = cos.(theta_o)
y_o = sin.(theta_o)

# render circle
plot(x_o, y_o, fill=true, fillcolor=:orange, linecolor=:black, linewidth=1, ratio=1, legend=false)
# render impc
plot!(impc[1,:], impc[2,:],ylabel = L"y(m)",xlabel = "x(m)",legendfontsize=10,line=:solid, color=:red,lw =2)
plot!(xlim=(-3.2, 3.2), ylim=(-2, 2))
title!(" Obtacle Avoidance HOCBF-iMPC")
# start and end points
scatter!([impc[1,1]], [impc[2,1]], color=:blue, marker=:diamond, label=false)
scatter!([3], [0], color=:red, marker=:diamond, label=false)





