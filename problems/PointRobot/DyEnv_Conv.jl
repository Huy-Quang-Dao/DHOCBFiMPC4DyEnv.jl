using LinearAlgebra
using Plots
using Kronecker
using SparseArrays
using OSQP
using LaTeXStrings
using MAT
using DHOCBFiMPC4DyEnv ###

##
#--------------------------------------HOCBF-iMPC-4DyEnv------------------------------------------------

# Setup
N = 24;   #Number of horizon 
dt = 0.1; 
global x0 = [-4.0; 0.0 ;0.0 ;0.0]; # Initial state
u0 = zeros(2, N);    # we may need to change this for a better warm-up start
K1 = 1000; # Maximum iteration times, jmax
nsim = 70; # Total time steps
n_obs = 4; # 1 obstacle

Itera_x = [];#This is to store iterative convergence of location x
Itera_y = [];#This is to store iterative convergence of location y
Itera_theta = [];#This is to store iterative convergence of orientation theta
Itera_v = [];#This is to store iterative convergence of speed v

# Dynamical obstacle
r_1 = 0.5;
r_2 = 0.5;
r_3 = 0.5;
r_4 = 0.5;
v_bar_1 = 1.5;
v_bar_2 = 1;
v_bar_3 = 1.5;
v_bar_4 = 0.5;
gamma1_1 = 4;
gamma2_1 = 4;
gamma1_2 = 4;
gamma2_2 = 4;
gamma1_3 = 4;
gamma2_3 = 4;
gamma1_4 = 4;
gamma2_4 = 4;
o0_1 = [-1.2;3];
o0_2 = [1.2;-3];
o0_3 = [-1.5;3];
o0_4 = [1.5;-3];

o1_impc = zeros(2, nsim + 1);
o2_impc = zeros(2, nsim + 1);
o3_impc = zeros(2, nsim + 1);
o4_impc = zeros(2, nsim + 1);
o1_bar = zeros(2, N+1);
o2_bar = zeros(2, N+1);
o3_bar = zeros(2, N+1);
o4_bar = zeros(2, N+1);

o1_impc[:,1] = o0_1;
o2_impc[:,1] = o0_2;
o3_impc[:,1] = o0_3;
o4_impc[:,1] = o0_4;

o1_bar[:,1] = o0_1;
o2_bar[:,1] = o0_2;
o3_bar[:,1] = o0_3;
o4_bar[:,1] = o0_4;

function o_n_1(x,v,dt)
    return x+[0;-v*dt];
end

function o_n_2(x,v,dt)
    return x+[0;v*dt];
end

function o_n_3(x,v,dt)
    return x+[-v*0.5*dt;-v*dt];
end

function o_n_4(x,v,dt)
    return x+[v*0.25*dt;v*dt];
end

for i_o = 1:N
    o1_bar[:,i_o+1] = o_n_1(o1_bar[:,i_o],v_bar_1,dt);
    o2_bar[:,i_o+1] = o_n_2(o2_bar[:,i_o],v_bar_2,dt);
    o3_bar[:,i_o+1] = o_n_3(o3_bar[:,i_o],v_bar_3,dt);
    o4_bar[:,i_o+1] = o_n_4(o4_bar[:,i_o],v_bar_4,dt);
end

# Final state,input
xr = [4; 0.1; 0; 0];
ur = [0; 0; 1; 1;1;1; 1; 1;1;1];

# State and Input Constraint 
umin = [-7; -5; -Inf; -Inf; -Inf; -Inf; -Inf; -Inf; -Inf; -Inf];
umax = [7; 5; Inf; Inf; Inf; Inf; Inf; Inf; Inf; Inf];
xmin = [-10; -10; -10; -10];
xmax = [ 10;  10;  10;  10];

Q = 1.8*diagm([10, 10, 10 ,10]);
QN = copy(Q);
R = Matrix{Float64}(I, 10, 10);
R[3,3] = 1000;
R[4,4] = 1000;
R[5,5] = 1000;
R[6,6] = 1000;
R[7,7] = 1000;
R[8,8] = 1000;
R[9,9] = 1000;
R[10,10] = 1000;

# create x_0
global x_0 = create_initial_states(point_robot,x0,u0,dt,N)

A = linearized_point_robot_A(x0, dt)
B = linearized_point_robot_B(dt)
B_bar = create_Bbar(n_obs,dt)
nx, nu = size(B_bar);

# Create HOCBF contraint 
abc_1 = tangentline(x_0,o1_bar,r_1);
Acbf_1 = hocbf1(abc_1, nx, nu,1, dt, gamma1_1, x0);
lcbf_1 = lhocbf1(abc_1);
ucbf_1 = Inf * ones(N, 1);
A2cbf_1 = hocbf2(abc_1, nx, nu,1, dt, gamma1_1, gamma2_1, x0);
lcbf2_1 = lhocbf2(abc_1, dt, gamma1_1, gamma2_1);
ucbf2_1 = Inf * ones(N-1, 1);

abc_2 = tangentline(x_0,o2_bar,r_2);
Acbf_2 = hocbf1(abc_2, nx, nu,2, dt, gamma1_2, x0);
lcbf_2 = lhocbf1(abc_2);
ucbf_2 = Inf * ones(N, 1);
A2cbf_2 = hocbf2(abc_2, nx, nu,2, dt, gamma1_2, gamma2_2, x0);
lcbf2_2 = lhocbf2(abc_2, dt, gamma1_2, gamma2_2);
ucbf2_2 = Inf * ones(N-1, 1);

abc_3 = tangentline(x_0,o3_bar,r_3);
Acbf_3 = hocbf1(abc_3, nx, nu,3, dt, gamma1_3, x0);
lcbf_3 = lhocbf1(abc_3);
ucbf_3 = Inf * ones(N, 1);
A2cbf_3 = hocbf2(abc_3, nx, nu,3, dt, gamma1_3, gamma2_3, x0);
lcbf2_3 = lhocbf2(abc_3, dt, gamma1_3, gamma2_3);
ucbf2_3 = Inf * ones(N-1, 1);

abc_4 = tangentline(x_0,o4_bar,r_4);
Acbf_4 = hocbf1(abc_4, nx, nu,4, dt, gamma1_4, x0);
lcbf_4 = lhocbf1(abc_4);
ucbf_4 = Inf * ones(N, 1);
A2cbf_4 = hocbf2(abc_4, nx, nu,4, dt, gamma1_4, gamma2_4, x0);
lcbf2_4 = lhocbf2(abc_4, dt, gamma1_4, gamma2_4);
ucbf2_4 = Inf * ones(N-1, 1);

# Cast MPC problem to a QP: x = (x(0),x(1),...,x(N),u(0),...,u(N-1))
# - quadratic objective
P = create_P(Q,QN,R,N);

# linear objective
q = create_q(xr,ur,Q,QN,R,N);

# - linear dynamics
Ax = approximateAx(x_0, dt, N, nx)

Bu = approximateBu(x_0, dt, N, nx, n_obs)

Cx = approximateCxu(x_0, u0, dt, N, nx)

Aeq = hcat(Ax, Bu)
leq = vcat(-x0, -Cx)
ueq = copy(leq)

# - input and state constraints
Aineq = sparse(Matrix(1.0I, (N+1)*nx + N*nu, (N+1)*nx + N*nu));
lineq = [repeat(xmin, N+1); repeat(umin, N)];
uineq = [repeat(xmax, N+1); repeat(umax, N)];

# - OSQP constraints
A = vcat(Aeq, Aineq, Acbf_1, A2cbf_1, Acbf_2, A2cbf_2, Acbf_3, A2cbf_3, Acbf_4, A2cbf_4);#Highest order mcbf=2
l = vec(vcat(leq, lineq, lcbf_1, lcbf2_1, lcbf_2, lcbf2_2, lcbf_3, lcbf2_3, lcbf_4, lcbf2_4));
u = vec(vcat(ueq, uineq, ucbf_1, ucbf2_1, ucbf_2, ucbf2_2, ucbf_3, ucbf2_3, ucbf_4, ucbf2_4));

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

impc = zeros(nx, nsim + 1);
impc[:, 1] = x0;
global ctrlx = res.x[1:(N+1)*nx];
global ctrlu = res.x[(N+1)*nx+1:(N+1)*nx+N*nu];

## iteration 1
for j = 1 : (K1-1)
    global storagex = copy(ctrlx);
    global storageu = copy(ctrlu);
    global x_0 = trans(x0, ctrlx, nx, N+1);
    u_0 = transu(ctrlu, nu, N);
    # Create HOCBF contraint 
    local abc_1 = tangentline(x_0,o1_bar,r_1);
    local Acbf_1 = hocbf1(abc_1, nx, nu,1, dt, gamma1_1, x0);
    local lcbf_1 = lhocbf1(abc_1);
    local ucbf_1 = Inf * ones(N, 1);
    local A2cbf_1 = hocbf2(abc_1, nx, nu,1, dt, gamma1_1, gamma2_1, x0);
    local lcbf2_1 = lhocbf2(abc_1, dt, gamma1_1, gamma2_1);
    local ucbf2_1 = Inf * ones(N-1, 1);

    local abc_2 = tangentline(x_0,o2_bar,r_2);
    local Acbf_2 = hocbf1(abc_2, nx, nu,2, dt, gamma1_2, x0);
    local lcbf_2 = lhocbf1(abc_2);
    local ucbf_2 = Inf * ones(N, 1);
    local A2cbf_2 = hocbf2(abc_2, nx, nu,2, dt, gamma1_2, gamma2_2, x0);
    local lcbf2_2 = lhocbf2(abc_2, dt, gamma1_2, gamma2_2);
    local ucbf2_2 = Inf * ones(N-1, 1);

    local abc_3 = tangentline(x_0,o3_bar,r_3);
    local Acbf_3 = hocbf1(abc_3, nx, nu,3, dt, gamma1_3, x0);
    local lcbf_3 = lhocbf1(abc_3);
    local ucbf_3 = Inf * ones(N, 1);
    local A2cbf_3 = hocbf2(abc_3, nx, nu,3, dt, gamma1_3, gamma2_3, x0);
    local lcbf2_3 = lhocbf2(abc_3, dt, gamma1_3, gamma2_3);
    local ucbf2_3 = Inf * ones(N-1, 1);

    local abc_4 = tangentline(x_0,o4_bar,r_4);
    local Acbf_4 = hocbf1(abc_4, nx, nu,4, dt, gamma1_4, x0);
    local lcbf_4 = lhocbf1(abc_4);
    local ucbf_4 = Inf * ones(N, 1);
    local A2cbf_4 = hocbf2(abc_4, nx, nu,4, dt, gamma1_4, gamma2_4, x0);
    local lcbf2_4 = lhocbf2(abc_4, dt, gamma1_4, gamma2_4);
    local ucbf2_4 = Inf * ones(N-1, 1);

    # Cast MPC problem to a QP: x = (x(0),x(1),...,x(N),u(0),...,u(N-1))
    # - quadratic objective
    local P = create_P(Q,QN,R,N);
    # - linear objective
    local q = create_q(xr,ur,Q,QN,R,N);

    # - linear dynamics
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
    local A = vcat(Aeq, Aineq, Acbf_1, A2cbf_1, Acbf_2, A2cbf_2, Acbf_3, A2cbf_3, Acbf_4, A2cbf_4);#Highest order mcbf=2
    local l = vec(vcat(leq, lineq, lcbf_1, lcbf2_1, lcbf_2, lcbf2_2, lcbf_3, lcbf2_3, lcbf_4, lcbf2_4));
    local u = vec(vcat(ueq, uineq, ucbf_1, ucbf2_1, ucbf_2, ucbf2_2, ucbf_3, ucbf2_3, ucbf_4, ucbf2_4));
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
o1_impc[:, 2] = o_n_1(o1_impc[:, 1],v_bar_1,dt);
o2_impc[:, 2] = o_n_2(o2_impc[:, 1],v_bar_2,dt);
o3_impc[:, 2] = o_n_3(o3_impc[:, 1],v_bar_3,dt);
o4_impc[:, 2] = o_n_4(o4_impc[:, 1],v_bar_4,dt);


##
for i = 1 : (nsim-1)
    for j = 1 : K1
    global o1_bar[:,1] = o1_impc[:, i+1];
    global o2_bar[:,1] = o2_impc[:, i+1];
    global o3_bar[:,1] = o3_impc[:, i+1];
    global o4_bar[:,1] = o4_impc[:, i+1];
    for i_o = 1:N
        global o1_bar[:,i_o+1] = o_n_1(o1_bar[:,i_o],v_bar_1,dt);
        global o2_bar[:,i_o+1] = o_n_2(o2_bar[:,i_o],v_bar_2,dt);
        global o3_bar[:,i_o+1] = o_n_3(o3_bar[:,i_o],v_bar_3,dt);
        global o4_bar[:,i_o+1] = o_n_4(o4_bar[:,i_o],v_bar_4,dt);
    end
    # Create HOCBF contraint 
    local abc_1 = tangentline(x_0,o1_bar,r_1);
    local Acbf_1 = hocbf1(abc_1, nx, nu,1, dt, gamma1_1, x0);
    local lcbf_1 = lhocbf1(abc_1);
    local ucbf_1 = Inf * ones(N, 1);
    local A2cbf_1 = hocbf2(abc_1, nx, nu,1, dt, gamma1_1, gamma2_1, x0);
    local lcbf2_1 = lhocbf2(abc_1, dt, gamma1_1, gamma2_1);
    local ucbf2_1 = Inf * ones(N-1, 1);

    local abc_2 = tangentline(x_0,o2_bar,r_2);
    local Acbf_2 = hocbf1(abc_2, nx, nu,2, dt, gamma1_2, x0);
    local lcbf_2 = lhocbf1(abc_2);
    local ucbf_2 = Inf * ones(N, 1);
    local A2cbf_2 = hocbf2(abc_2, nx, nu,2, dt, gamma1_2, gamma2_2, x0);
    local lcbf2_2 = lhocbf2(abc_2, dt, gamma1_2, gamma2_2);
    local ucbf2_2 = Inf * ones(N-1, 1);

    local abc_3 = tangentline(x_0,o3_bar,r_3);
    local Acbf_3 = hocbf1(abc_3, nx, nu,3, dt, gamma1_3, x0);
    local lcbf_3 = lhocbf1(abc_3);
    local ucbf_3 = Inf * ones(N, 1);
    local A2cbf_3 = hocbf2(abc_3, nx, nu,3, dt, gamma1_3, gamma2_3, x0);
    local lcbf2_3 = lhocbf2(abc_3, dt, gamma1_3, gamma2_3);
    local ucbf2_3 = Inf * ones(N-1, 1);

    local abc_4 = tangentline(x_0,o4_bar,r_4);
    local Acbf_4 = hocbf1(abc_4, nx, nu,4, dt, gamma1_4, x0);
    local lcbf_4 = lhocbf1(abc_4);
    local ucbf_4 = Inf * ones(N, 1);
    local A2cbf_4 = hocbf2(abc_4, nx, nu,4, dt, gamma1_4, gamma2_4, x0);
    local lcbf2_4 = lhocbf2(abc_4, dt, gamma1_4, gamma2_4);
    local ucbf2_4 = Inf * ones(N-1, 1);

    # Cast MPC problem to a QP: x = (x(0),x(1),...,x(N),u(0),...,u(N-1))
    # - quadratic objective
    local P = create_P(Q,QN,R,N);
    # - linear objective
    local q = create_q(xr,ur,Q,QN,R,N);

    # - linear dynamics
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
    local A = vcat(Aeq, Aineq, Acbf_1, A2cbf_1, Acbf_2, A2cbf_2, Acbf_3, A2cbf_3, Acbf_4, A2cbf_4);#Highest order mcbf=2
    local l = vec(vcat(leq, lineq, lcbf_1, lcbf2_1, lcbf_2, lcbf2_2, lcbf_3, lcbf2_3, lcbf_4, lcbf2_4));
    local u = vec(vcat(ueq, uineq, ucbf_1, ucbf2_1, ucbf_2, ucbf2_2, ucbf_3, ucbf2_3, ucbf_4, ucbf2_4));
 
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

    if i == 7 #Get several open-loop trajectories at different iterations predicted at t = 7
    #  Itera_x = [Itera_x; ctrlx(1:4:(N*nx)+1)'];
    #  Itera_y = [Itera_y; ctrlx(2:4:(N*nx)+2)'];
    #  Itera_theta = [Itera_theta; ctrlx(3:4:(N*nx)+3)'];
    #  Itera_v = [Itera_v; ctrlx(4:4:(N*nx)+4)'];
        push!(Itera_x, ctrlx[1:4:(N*nx)+1]');
        push!(Itera_y, ctrlx[2:4:(N*nx)+2]')
        push!(Itera_theta, ctrlx[3:4:(N*nx)+3]')
        push!(Itera_v, ctrlx[4:4:(N*nx)+4]')
    end
     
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
    global o1_impc[:, i+2] = o_n_1(o1_impc[:, i+1],v_bar_1,dt);
    global o2_impc[:, i+2] = o_n_2(o2_impc[:, i+1],v_bar_2,dt);
    global o3_impc[:, i+2] = o_n_3(o3_impc[:, i+1],v_bar_3,dt);
    global o4_impc[:, i+2] = o_n_4(o4_impc[:, i+1],v_bar_4,dt);
 end


 path = "C:/MyWork/Đồ án tốt nghiệp/Toolbox/DHOCBFiMPC4DyEnv/problems/PointRobot/matfile/Data4.mat"
 matwrite(path, Dict("Itera_x" => Itera_x,
                      "Itera_y" => Itera_y,
                      "Itera_theta" => Itera_theta,
                      "Itera_v" => Itera_v))





