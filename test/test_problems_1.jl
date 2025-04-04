using LinearAlgebra
using Plots
using Kronecker
using SparseArrays
using OSQP
using LaTeXStrings

##
#--------------------------------------iMPC-DCBF------------------------------------------------
xo = 0;
yo = 0;
r_1 = 0.5;
r_2 = 0.5;
r_3 = 0.5;
r_4 = 0.5;
v_xe_1 = 1.5;
v_xe_2 = 1;
v_xe_3 = 1.5;
v_xe_4 = 0.5;
N = 24;#Number of horizon
K1 = 1000;#Maximum iteration times, jmax
K = 400;#Maximum iteration times, jmax
dt = 0.1;
gamma1_1 = 4;
gamma2_1 = 4;
gamma1_2 = 4;
gamma2_2 = 4;
gamma1_3 = 4;
gamma2_3 = 4;
gamma1_4 = 4;
gamma2_4 = 4;
nsim = 70;#Total time steps
Itera_x = [];#This is to store iterative convergence of location x
Itera_y = [];#This is to store iterative convergence of location y
Itera_theta = [];#This is to store iterative convergence of orientation theta
Itera_v = [];#This is to store iterative convergence of speed v
o_ob = zeros(2,N+1);

# Constraints

umin = [-7; -5; -Inf; -Inf; -Inf; -Inf; -Inf; -Inf; -Inf; -Inf];
umax = [7; 5; Inf; Inf; Inf; Inf; Inf; Inf; Inf; Inf];
xmin = [-10; -10; -10; -10];
xmax = [ 10;  10;  10;  10];

Q = diagm([10, 10, 10 ,10]);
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

global x0 = [-4.0; 0.0 ;0.0 ;0.0];
o0_1 = [-1.2;3];
o0_2 = [1.2;-3];
o0_3 = [-1.5;3];
o0_4 = [1.5;-3];
xr = [4; 0.1; 0; 0];
ur = [0; 0; 1; 1;1;1; 1; 1;1;1];

BB = [0 0 0 0 0 0 0 0 0 0;0 0 0 0 0 0 0 0 0 0;dt 0 0 0 0 0 0 0 0 0;0 dt 0 0 0 0 0 0 0 0];
nx, nu = size(BB);


global u_0 = zeros(nu, N);
u0 = zeros(nu, 1);# we may need to change this for a better warm-up start
impc = zeros(nx, nsim + 1);
impc[:, 1] = x0;
global x0new = copy(x0);

global x_0 = copy(x0new);

o1_impc = zeros(2, nsim + 1);
o2_impc = zeros(2, nsim + 1);
o3_impc = zeros(2, nsim + 1);
o4_impc = zeros(2, nsim + 1);
o1_xe = zeros(2, N+1);
o2_xe = zeros(2, N+1);
o3_xe = zeros(2, N+1);
o4_xe = zeros(2, N+1);

o1_impc[:,1] = o0_1;
o2_impc[:,1] = o0_2;
o3_impc[:,1] = o0_3;
o4_impc[:,1] = o0_4;

o1_xe[:,1] = o0_1;
o2_xe[:,1] = o0_2;
o3_xe[:,1] = o0_3;
o4_xe[:,1] = o0_4;

for i=1 : (N)
    global x0new = [dt*x0new[4]*cos(x0new[3])+x0new[1];dt*x0new[4]*sin(x0new[3])+x0new[2];dt*u0[1]+x0new[3];dt*u0[2]+x0new[4]];
    global x_0 = hcat(x_0 ,x0new);
end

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
    o1_xe[:,i_o+1] = o_n_1(o1_xe[:,i_o],v_xe_1,dt);
    o2_xe[:,i_o+1] = o_n_2(o2_xe[:,i_o],v_xe_2,dt);
    o3_xe[:,i_o+1] = o_n_3(o3_xe[:,i_o],v_xe_3,dt);
    o4_xe[:,i_o+1] = o_n_4(o4_xe[:,i_o],v_xe_4,dt);
end

# Linearize the CBF constraints (get a, b, c for lines)
function tangentline(xy, o, r)
    xx, _ = size(xy)  # xx = 2, yy = N+1
    xy = xy[1:end-2, :]  # this part should be changed for other case
    xx, yy = size(xy)  # xx = 2, yy = N+1
    abc = zeros(xx+1, yy)  # intersection points

    for i in 1:yy
        abc[1,i] = o[1,i] - xy[1,i]
        abc[2,i] = o[2,i] - xy[2,i]

        x_1 = o[1,i] - abs(abc[1,i])*r / sqrt(abc[1,i]^2 + abc[2,i]^2)
        y_1 = o[2,i] - abs(abc[2,i])*r / sqrt(abc[1,i]^2 + abc[2,i]^2)
        x_2 = o[1,i] + abs(abc[1,i])*r / sqrt(abc[1,i]^2 + abc[2,i]^2)
        y_2 = o[2,i] + abs(abc[2,i])*r / sqrt(abc[1,i]^2 + abc[2,i]^2)

        if (abc[1,i] <= 0) && (abc[2,i] <= 0)
            abc[3,i] = -abc[1,i]*x_2 - abc[2,i]*y_2
        elseif (abc[1,i] >= 0) && (abc[2,i] <= 0)
            abc[3,i] = -abc[1,i]*x_1 - abc[2,i]*y_2
        elseif (abc[1,i] >= 0) && (abc[2,i] >= 0)
            abc[3,i] = -abc[1,i]*x_1 - abc[2,i]*y_1
        elseif (abc[1,i] <= 0) && (abc[2,i] >= 0)
            abc[3,i] = -abc[1,i]*x_2 - abc[2,i]*y_1
        end

        abc[:,i] .= -abc[:,i]
    end

    return abc
end

# Get CBF constraints matrix 
function cbfmat(abc, nx, nu,m, dt, gamma, x0)
_, yy = size(abc);
Acbfx = zeros((yy-1), yy*nx);
Acbfu = zeros((yy-1), (yy-1)*nu);
for i = 1 : (yy-1)
    Acbfx[i, (i*nx)+1] = abc[1, (i+1)];
    Acbfx[i, (i*nx)+2] = abc[2, (i+1)];
end
for i = 1 : (yy-1)
    Acbfu[i, ((i-1)*nu+2*m+1)] = - (1 - dt * gamma)^(i) * (abc[1, 1] * x0[1, 1] + abc[2, 1] * x0[2, 1] + abc[3, 1]);
end
Acbf = hcat(Acbfx,Acbfu);
return Acbf
end

# Get A2cbf
function cbfmat2(abc, nx, nu,m, dt, gamma1, gamma2, x0)
_, yy = size(abc);
Acbfx2 = zeros((yy-2), yy*nx);
Acbfx22 = zeros((yy-2), yy*nx);
Acbfu2 = zeros((yy-2), (yy-1)*nu);
for i = 1 : (yy-2)
    Acbfx2[i, (i*nx)+1] = (gamma1-1/dt)*abc[1, (i+1)];
    Acbfx2[i, (i*nx)+2] = (gamma1-1/dt)*abc[2, (i+1)];
    Acbfx2[i, ((i+1)*nx)+1] = (1/dt)*abc[1, (i+2)];
    Acbfx2[i, ((i+1)*nx)+2] = (1/dt)*abc[2, (i+2)];
end
for i = 1 : (yy-2)
    Acbfx22[i, (1*nx)+1] = -(1-dt*gamma2)^(i)/dt*abc[1, (1+1)];
    Acbfx22[i, (1*nx)+2] = -(1-dt*gamma2)^(i)/dt*abc[2, (1+1)];
end
Acbfx2 = Acbfx2 + Acbfx22;
for i = 1 : (yy-2)
    Acbfu2[i, ((i-1)*nu+2*m+2)] = - (1 - dt * gamma2)^(i)*(gamma1-1/dt)*(abc[1, 1] * x0[1, 1] + abc[2, 1] * x0[2, 1] + abc[3, 1]);
end
A2cbf = hcat(Acbfx2, Acbfu2);
return A2cbf
end

# Get lcbf2
function getlcbf2(abc, dt, gamma1, gamma2)
_, yy = size(abc);
lcbf2 = zeros((yy-2),1);
for i = 1 : (yy-2)
    lcbf2[i, 1] = -abc[3, (i+2)]/dt-(gamma1-1/dt)*abc[3, (i+1)]+(1 - dt * gamma2)^(i)*abc[3, (1+1)]/dt;
end
return lcbf2
end

abc_1 = tangentline(x_0,o1_xe,r_1);
Acbf_1 = cbfmat(abc_1, nx, nu,1, dt, gamma1_1, x0);
lcbf_1 = -abc_1[3, :];
deleteat!(lcbf_1, 1);
ucbf_1 = Inf * ones(N, 1);
A2cbf_1 = cbfmat2(abc_1, nx, nu,1, dt, gamma1_1, gamma2_1, x0);
lcbf2_1 = getlcbf2(abc_1, dt, gamma1_1, gamma2_1);
ucbf2_1 = Inf * ones(N-1, 1);

abc_2 = tangentline(x_0,o2_xe,r_2);
Acbf_2 = cbfmat(abc_2, nx, nu,2, dt, gamma1_2, x0);
lcbf_2 = -abc_2[3, :];
deleteat!(lcbf_2, 1);
ucbf_2 = Inf * ones(N, 1);
A2cbf_2 = cbfmat2(abc_2, nx, nu,2, dt, gamma1_2, gamma2_2, x0);
lcbf2_2 = getlcbf2(abc_2, dt, gamma1_2, gamma2_2);
ucbf2_2 = Inf * ones(N-1, 1);

abc_3 = tangentline(x_0,o3_xe,r_3);
Acbf_3 = cbfmat(abc_3, nx, nu,3, dt, gamma1_3, x0);
lcbf_3 = -abc_3[3, :];
deleteat!(lcbf_3, 1);
ucbf_3 = Inf * ones(N, 1);
A2cbf_3 = cbfmat2(abc_3, nx, nu,3, dt, gamma1_3, gamma2_3, x0);
lcbf2_3 = getlcbf2(abc_3, dt, gamma1_3, gamma2_3);
ucbf2_3 = Inf * ones(N-1, 1);

abc_4 = tangentline(x_0,o4_xe,r_4);
Acbf_4 = cbfmat(abc_4, nx, nu,4, dt, gamma1_4, x0);
lcbf_4 = -abc_4[3, :];
deleteat!(lcbf_4, 1);
ucbf_4 = Inf * ones(N, 1);
A2cbf_4 = cbfmat2(abc_4, nx, nu,4, dt, gamma1_4, gamma2_4, x0);
lcbf2_4 = getlcbf2(abc_4, dt, gamma1_4, gamma2_4);
ucbf2_4 = Inf * ones(N-1, 1);
# Cast MPC problem to a QP: x = (x(0),x(1),...,x(N),u(0),...,u(N-1))
# - quadratic objective
P = [kron(sparse(Matrix(1.0I, N, N)), Q)  zeros(N*size(Q,1), size(QN,2)+N*size(R,1));
     zeros(size(QN,1), N*size(Q,2))    QN   zeros(size(QN,1), N*size(R,1));
     zeros(N*size(R,1), N*size(Q,1)+size(QN,2))  kron(sparse(Matrix(1.0I, N, N)), R) ];

# linear objective
q = [repeat(-Q * xr, N); -QN * xr; repeat(-R * ur, N)];


# Get AA matrix
function getaa(x0, dt)
 AA = [1 0 -x0[4]*sin(x0[3])*dt cos(x0[3])*dt;0 1 x0[4]*cos(x0[3])*dt sin(x0[3])*dt;0 0 1 0;0 0 0 1];
 return AA
end

# Get Ax matrix
function getax(x_0, dt, N, nx)
x0 = x_0[:,1];
AA = getaa(x0, dt);
Ax = kron(sparse(Matrix(1.0I, N+1, N+1)), -sparse(Matrix(1.0I, nx, nx))) + kron(spdiagm(1 => ones(N), 0 => zeros(N+1))', AA);
for i = 1 : (N-1)
   x0 = x_0[:,i+1];
   AA = getaa(x0, dt);
   Ax[nx*(i+1)+1:nx*(i+1)+nx,nx*i+1:nx*i+nx] = AA;
end
return Ax
end

# Get CC matrix
function getcc(x0, x1, u0, dt)
 CC = [x0[4]*sin(x0[3])*x0[3]*dt-x0[4]*cos(x0[3])*dt+x1[1]-x0[1];-x0[4]*cos(x0[3])*x0[3]*dt-x0[4]*sin(x0[3])*dt+x1[2]-x0[2];-u0[1]*dt+x1[3]-x0[3];-u0[2]*dt+x1[4]-x0[4]];
 return CC
end

# Get Cx matrix
function getcx(x_0, u_0, dt, N, nx)
Cx = zeros(N*nx, 1);
for i = 1 : N
    u0 = u_0[:,i];
    x0 = x_0[:,i];
    x1 = x_0[:,i+1];
    CC = getcc(x0, x1, u0, dt);
    Cx[(i-1)*nx+1:(i-1)*nx+nx] = CC;
end
return Cx
end

# - linear dynamics
Ax = getax(x_0, dt, N, nx);
Bu = kron(vcat(spzeros(1,N),sparse(Matrix(1.0I, N, N))), BB);
Cx = getcx(x_0, u_0, dt, N, nx);
Aeq = hcat(Ax, Bu);
leq = vcat(-x0, -Cx);
ueq = copy(leq);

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
 
global ctrlx = res.x[1:(N+1)*nx];
global ctrlu = res.x[(N+1)*nx+1:(N+1)*nx+N*nu];

# Transfer vector x into matrix 
function trans(x0, vector, nxx, nyy)#nxx=nx,nyy=N+1
 res = zeros(nxx, nyy);
 res[:,1] = x0;
 for i = 1 : (nyy -1)
     res[:,i+1]= vector[((i)*nxx+1):(i+1)*nxx];
 end   
 return res
end

# Transfer vector u into matrix 
function transu(vector, nxx, nyy)#nxx=nu,nyy=N
 resu = zeros(nxx, nyy);
 for i = 1 : (nyy)
     resu[:,i]= vector[((i-1)*nxx+1):(i)*nxx];
 end   
 return resu
end


# Rewrite u vector
function rewrite(vector, nu, N)
append = vector[(N-1)*nu+1:N*nu];
deleteat!(vector, 1:nu);
reu = vcat(vector,append);
return reu
end

# Get new x_0
function newinit(x0, ctrlu, nx, nu, N, dt)
 x_0 = zeros(nx, N+1);
 x_0[:, 1] = x0;
 for i=1 : N
    u0 = ctrlu[(i-1)*nu+1:i*nu];
    x0 = [dt*x0[4]*cos(x0[3])+x0[1];dt*x0[4]*sin(x0[3])+x0[2];dt*u0[1]+x0[3];dt*u0[2]+x0[4]];
    x_0[:, i + 1] = x0;
 end
 return x_0
end


##
for j = 1 : (K1-1)
    global storagex = copy(ctrlx);
    global storageu = copy(ctrlu);
    x_0 = trans(x0, ctrlx, nx, N+1);
    u_0 = transu(ctrlu, nu, N);

    local abc_1 = tangentline(x_0,o1_xe,r_1);
    local Acbf_1 = cbfmat(abc_1, nx, nu,1, dt, gamma1_1, x0);
    local lcbf_1 = -abc_1[3, :];
    deleteat!(lcbf_1, 1);
    local ucbf_1 = Inf * ones(N, 1);
    local A2cbf_1 = cbfmat2(abc_1, nx, nu,1, dt, gamma1_1, gamma2_1, x0);
    local lcbf2_1 = getlcbf2(abc_1, dt, gamma1_1, gamma2_1);
    local ucbf2_1 = Inf * ones(N-1, 1);

    local abc_2 = tangentline(x_0,o2_xe,r_2);
    local Acbf_2 = cbfmat(abc_2, nx, nu,1, dt, gamma1_2, x0);
    local lcbf_2 = -abc_2[3, :];
    deleteat!(lcbf_2, 1);
    local ucbf_2 = Inf * ones(N, 1);
    local A2cbf_2 = cbfmat2(abc_2, nx, nu,1, dt, gamma1_2, gamma2_2, x0);
    local lcbf2_2 = getlcbf2(abc_2, dt, gamma1_2, gamma2_2);
    local ucbf2_2 = Inf * ones(N-1, 1);

    local abc_3 = tangentline(x_0,o3_xe,r_3);
    local Acbf_3 = cbfmat(abc_3, nx, nu,1, dt, gamma1_3, x0);
    local lcbf_3 = -abc_3[3, :];
    deleteat!(lcbf_3, 1);
    local ucbf_3 = Inf * ones(N, 1);
    local A2cbf_3 = cbfmat2(abc_3, nx, nu,1, dt, gamma1_3, gamma2_3, x0);
    local lcbf2_3 = getlcbf2(abc_3, dt, gamma1_3, gamma2_3);
    local ucbf2_3 = Inf * ones(N-1, 1);

    local abc_4 = tangentline(x_0,o4_xe,r_4);
    local Acbf_4 = cbfmat(abc_4, nx, nu,1, dt, gamma1_4, x0);
    local lcbf_4 = -abc_4[3, :];
    deleteat!(lcbf_4, 1);
    local ucbf_4 = Inf * ones(N, 1);
    local A2cbf_4 = cbfmat2(abc_4, nx, nu,1, dt, gamma1_4, gamma2_4, x0);
    local lcbf2_4 = getlcbf2(abc_4, dt, gamma1_4, gamma2_4);
    local ucbf2_4 = Inf * ones(N-1, 1);

    # Cast MPC problem to a QP: x = (x(0),x(1),...,x(N),u(0),...,u(N-1))
    # - quadratic objective
    local P = [kron(sparse(Matrix(1.0I, N, N)), Q)  zeros(N*size(Q,1), size(QN,2)+N*size(R,1));
     zeros(size(QN,1), N*size(Q,2))    QN   zeros(size(QN,1), N*size(R,1));
     zeros(N*size(R,1), N*size(Q,1)+size(QN,2))  kron(sparse(Matrix(1.0I, N, N)), R) ];
    # - linear objective
    local q = [repeat(-Q * xr, N); -QN * xr; repeat(-R * ur, N)];
    # - linear dynamics
    # - linear dynamics
    # - linear dynamics
    local Ax = getax(x_0, dt, N, nx);
    local Bu = kron(vcat(spzeros(1,N),sparse(Matrix(1.0I, N, N))), BB);
    local Cx = getcx(x_0, u_0, dt, N, nx);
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
global x0 = [dt*x0[4]*cos(x0[3])+x0[1];dt*x0[4]*sin(x0[3])+x0[2];dt*ctrl[1]+x0[3];dt*ctrl[2]+x0[4]];
ctrlu = rewrite(ctrlu, nu, N);
x_0 = newinit(x0, ctrlu, nx, nu, N, dt);
u_0 = transu(ctrlu, nu, N);
impc[:, 2] = copy(x0);
storagex = copy(ctrlx);
storageu = copy(ctrlu);
o1_impc[:, 2] = o_n_1(o1_impc[:, 1],v_xe_1,dt);
o2_impc[:, 2] = o_n_2(o2_impc[:, 1],v_xe_2,dt);
o3_impc[:, 2] = o_n_3(o3_impc[:, 1],v_xe_3,dt);
o4_impc[:, 2] = o_n_4(o4_impc[:, 1],v_xe_4,dt);

##
for i = 1 : (nsim-1)
   for j = 1 : K
    global o1_xe[:,1] = o1_impc[:, i+1];
    global o2_xe[:,1] = o2_impc[:, i+1];
    global o3_xe[:,1] = o3_impc[:, i+1];
    global o4_xe[:,1] = o4_impc[:, i+1];
    for i_o = 1:N
        global o1_xe[:,i_o+1] = o_n_1(o1_xe[:,i_o],v_xe_1,dt);
        global o2_xe[:,i_o+1] = o_n_2(o2_xe[:,i_o],v_xe_2,dt);
        global o3_xe[:,i_o+1] = o_n_3(o3_xe[:,i_o],v_xe_3,dt);
        global o4_xe[:,i_o+1] = o_n_4(o4_xe[:,i_o],v_xe_4,dt);
    end
    
    local abc_1 = tangentline(x_0,o1_xe,r_1);
    local Acbf_1 = cbfmat(abc_1, nx, nu,1, dt, gamma1_1, x0);
    local lcbf_1 = -abc_1[3, :];
    deleteat!(lcbf_1, 1);
    local ucbf_1 = Inf * ones(N, 1);
    local A2cbf_1 = cbfmat2(abc_1, nx, nu,1, dt, gamma1_1, gamma2_1, x0);
    local lcbf2_1 = getlcbf2(abc_1, dt, gamma1_1, gamma2_1);
    local ucbf2_1 = Inf * ones(N-1, 1);

    local abc_2 = tangentline(x_0,o2_xe,r_2);
    local Acbf_2 = cbfmat(abc_2, nx, nu,1, dt, gamma1_2, x0);
    local lcbf_2 = -abc_2[3, :];
    deleteat!(lcbf_2, 1);
    local ucbf_2 = Inf * ones(N, 1);
    local A2cbf_2 = cbfmat2(abc_2, nx, nu,1, dt, gamma1_2, gamma2_2, x0);
    local lcbf2_2 = getlcbf2(abc_2, dt, gamma1_2, gamma2_2);
    local ucbf2_2 = Inf * ones(N-1, 1);

    local abc_3 = tangentline(x_0,o3_xe,r_3);
    local Acbf_3 = cbfmat(abc_3, nx, nu,1, dt, gamma1_3, x0);
    local lcbf_3 = -abc_3[3, :];
    deleteat!(lcbf_3, 1);
    local ucbf_3 = Inf * ones(N, 1);
    local A2cbf_3 = cbfmat2(abc_3, nx, nu,1, dt, gamma1_3, gamma2_3, x0);
    local lcbf2_3 = getlcbf2(abc_3, dt, gamma1_3, gamma2_3);
    local ucbf2_3 = Inf * ones(N-1, 1);

    local abc_4 = tangentline(x_0,o4_xe,r_4);
    local Acbf_4 = cbfmat(abc_4, nx, nu,1, dt, gamma1_4, x0);
    local lcbf_4 = -abc_4[3, :];
    deleteat!(lcbf_4, 1);
    local ucbf_4 = Inf * ones(N, 1);
    local A2cbf_4 = cbfmat2(abc_4, nx, nu,1, dt, gamma1_4, gamma2_4, x0);
    local lcbf2_4 = getlcbf2(abc_4, dt, gamma1_4, gamma2_4);
    local ucbf2_4 = Inf * ones(N-1, 1);

    # Cast MPC problem to a QP: x = (x(0),x(1),...,x(N),u(0),...,u(N-1))
    # - quadratic objective
    local P = [kron(sparse(Matrix(1.0I, N, N)), Q)  zeros(N*size(Q,1), size(QN,2)+N*size(R,1));
     zeros(size(QN,1), N*size(Q,2))    QN   zeros(size(QN,1), N*size(R,1));
     zeros(N*size(R,1), N*size(Q,1)+size(QN,2))  kron(sparse(Matrix(1.0I, N, N)), R) ];
    # - linear objective
    local q = [repeat(-Q * xr, N); -QN * xr; repeat(-R * ur, N)];
    # - linear dynamics
    # - linear dynamics
    # - linear dynamics
    local Ax = getax(x_0, dt, N, nx);
    local Bu = kron(vcat(spzeros(1,N),sparse(Matrix(1.0I, N, N))), BB);
    local Cx = getcx(x_0, u_0, dt, N, nx);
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
    prob = OSQP.Model();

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

    # if i == 6 #Get several open-loop trajectories at different iterations predicted at t = 6
    #  Itera_x = [Itera_x; ctrlx(1:4:(N*nx)+1)'];
    #  Itera_y = [Itera_y; ctrlx(2:4:(N*nx)+2)'];
    #  Itera_theta = [Itera_theta; ctrlx(3:4:(N*nx)+3)'];
    #  Itera_v = [Itera_v; ctrlx(4:4:(N*nx)+4)'];
    # end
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
   global x0 = [dt*x0[4]*cos(x0[3])+x0[1];dt*x0[4]*sin(x0[3])+x0[2];dt*ctrl[1]+x0[3];dt*ctrl[2]+x0[4]];
   global ctrlu = rewrite(ctrlu, nu, N);
   global x_0 = newinit(x0, ctrlu, nx, nu, N, dt);
   global u_0 = transu(ctrlu, nu, N);
   global impc[:, i+2] = copy(x0);
   global o1_impc[:, i+2] = o_n_1(o1_impc[:, i+1],v_xe_1,dt);
   global o2_impc[:, i+2] = o_n_2(o2_impc[:, i+1],v_xe_2,dt);
   global o3_impc[:, i+2] = o_n_3(o3_impc[:, i+1],v_xe_3,dt);
   global o4_impc[:, i+2] = o_n_4(o4_impc[:, i+1],v_xe_4,dt);
end










