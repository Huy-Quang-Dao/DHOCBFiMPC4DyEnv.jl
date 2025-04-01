using LinearAlgebra
using Plots
using Kronecker
using SparseArrays
using OSQP
using LaTeXStrings
# a warm-up start U^0_0 => X^0_0 with x_0
# function create_initial_states(f::Function,x0::Vector{Float64},u0::Matrix{Float64},dt,N::Int)
#     @assert isa(f, Function) "This is not function!"
#     @assert isa(u0, Matrix{Float64}) "Input control should be Matrix{Float64}"

#     u0_0 = u0[:,1];
#     x_new = f(x0,u0_0,dt);
#     n = length(x_new);
#     x_0 = zeros(n,N+1);
#     for i = 1 : (N)
#         x_0[:,i+1] = [dt*x_0[4,i]*cos(x_0[3,i])+x_0[1,i];dt*x_0[4,i]*sin(x_0[3,i])+x_0[2,i];dt*u0[1,i]+x_0[3,i];dt*u0[2,i]+x_0[4,i]];
#     end
#     return x_0
# end
function create_initial_states(f::Function,x0::Vector{Float64},u0::Matrix{Float64},dt,N::Int)
    """
    Create initial states x_0 for iMPC
    :param f: dynamical system
    :param x0: start state
    :param u0: initial guess control input
    :param dt: sampling time
    :param N: length of horizon
    :return: initial states x_0 for iMPC
    """
    u0_0 = u0[:,1];
    x_new = f(x0,u0_0,dt);
    n = length(x_new);
    x_0 = zeros(n,N+1);
    x_0[:,1] = x0;
    for i = 1 : (N)
        x_0[:,i+1] = f(x_0[:,i],u0[:,i],dt);
    end
    return x_0
end

function newinit(f,x0, ctrlu, nx, nu, N, dt)
    x_0 = zeros(nx, N+1);
    x_0[:, 1] = x0;
    for i=1 : N
       u0 = ctrlu[(i-1)*nu+1:i*nu];
       x0 = f(x0,u0,dt);
       x_0[:, i + 1] = x0;
    end
    return x_0
end

# Cast MPC problem to a QP: x = (x(0),x(1),...,x(N),u(0),...,u(N-1))
"""
QP: min_x ((1/2)x'Px + q'x)
s.t l <= Ax <= u
"""
function create_P(Q,QN,R,N)
    """
    Create P in QP
    :param Q: dynamical system
    :param QN: start state
    :param R: initial guess control input
    :param N: length of horizon
    :return: P in QP
    """
    P = [kron(sparse(Matrix(1.0I, N, N)), Q)  zeros(N*size(Q,1), size(QN,2)+N*size(R,1));
     zeros(size(QN,1), N*size(Q,2))    QN   zeros(size(QN,1), N*size(R,1));
     zeros(N*size(R,1), N*size(Q,1)+size(QN,2))  kron(sparse(Matrix(1.0I, N, N)), R) ];
    return P
end

function create_q(xr,ur,Q,QN,R,N)
    """
    Create q in QP
    :param xr: final state
    :param ur: final input
    :param Q: dynamical system
    :param QN: start state
    :param R: initial guess control input
    :param N: length of horizon
    :return: q in QP
    """
    q = [repeat(-Q * xr, N); -QN * xr; repeat(-R * ur, N)];
    return q
end

#  CBF constaints are linearized in each step (=> a, b, c: ax+by+c=0)
function tangentline(xy, o, r)
    """
    Create set of tangents for iMPC
    :param xy: robot states
    :param o: obstacle location
    :param r: safe distance
    :return: set of tangents for iMPC
    """
    xy = xy[1:2, :]  # 2D env , x,y: location
    xx, yy = size(xy)  # xx = 2, yy = N+1
    abc = zeros(xx+1, yy)  # ax+by+c = 0

    for i in 1:yy
        abc[1,i] = o[1,i] - xy[1,i] # a
        abc[2,i] = o[2,i] - xy[2,i] # b

        # intersection point
        x_1 = o[1,i] - abs(abc[1,i])*r / sqrt(abc[1,i]^2 + abc[2,i]^2)
        y_1 = o[2,i] - abs(abc[2,i])*r / sqrt(abc[1,i]^2 + abc[2,i]^2)
        x_2 = o[1,i] + abs(abc[1,i])*r / sqrt(abc[1,i]^2 + abc[2,i]^2)
        y_2 = o[2,i] + abs(abc[2,i])*r / sqrt(abc[1,i]^2 + abc[2,i]^2)

        #c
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

    return abc # return set of tangents
end

## HOCBF 1
#   hocbf1 * x >= lhocbf1
function hocbf1(abc, nx, nu,m, dt, gamma, x0)
    """
    Create 1st order control barrier function (linearized) for iMPC
    :param abc: set of tangents
    :param nx,nu: size(Bbar) 
    :param m: m th obstacle
    :param dt: sampling time
    :param gamma: constant
    :param x0: start state
    :return: 1st order control barrier function (linearized) for iMPC
    """
    _, yy = size(abc);
    hocbf1_x = zeros((yy-1), yy*nx);
    hocbf1_u = zeros((yy-1), (yy-1)*nu);
    for i = 1 : (yy-1)
        hocbf1_x[i, (i*nx)+1] = abc[1, (i+1)];
        hocbf1_x[i, (i*nx)+2] = abc[2, (i+1)];
    end
    for i = 1 : (yy-1)
        hocbf1_u[i, ((i-1)*nu+2*m+1)] = - (1 - dt * gamma)^(i) * (abc[1, 1] * x0[1, 1] + abc[2, 1] * x0[2, 1] + abc[3, 1]);
    end
    hocbf_1 = hcat(hocbf1_x,hocbf1_u);
    return hocbf_1
end

function lhocbf1(abc)
    """
    Create left side of 1st order control barrier function (linearized) for iMPC
    :param abc: set of tangents
    :return: left side of 1st order control barrier function (linearized) for iMPC
    """
    lhocbf_1 = -abc[3, :];
    deleteat!(lhocbf_1, 1);
    return lhocbf_1
end

## HOCBF 2
#   hocbf2 * x >= lhocbf2
function hocbf2(abc, nx, nu,m, dt, gamma1, gamma2, x0)
    """
    Create 2nd order control barrier function (linearized) for iMPC
    :param abc: set of tangents
    :param nx,nu: size(Bbar) 
    :param m: m th obstacle
    :param dt: sampling time
    :param gamma1,gamma2: constant
    :param x0: start state
    :return: 2nd order control barrier function (linearized) for iMPC
    """
    _, yy = size(abc);
    hocbf2_x = zeros((yy-2), yy*nx);
    hocbf22_x = zeros((yy-2), yy*nx);
    hocbf2_u = zeros((yy-2), (yy-1)*nu);
    for i = 1 : (yy-2)
        hocbf2_x[i, (i*nx)+1] = (gamma1-1/dt)*abc[1, (i+1)];
        hocbf2_x[i, (i*nx)+2] = (gamma1-1/dt)*abc[2, (i+1)];
        hocbf2_x[i, ((i+1)*nx)+1] = (1/dt)*abc[1, (i+2)];
        hocbf2_x[i, ((i+1)*nx)+2] = (1/dt)*abc[2, (i+2)];
    end
    for i = 1 : (yy-2)
        hocbf22_x[i, (1*nx)+1] = -(1-dt*gamma2)^(i)/dt*abc[1, (1+1)];
        hocbf22_x[i, (1*nx)+2] = -(1-dt*gamma2)^(i)/dt*abc[2, (1+1)];
    end
    hocbf2_x = hocbf2_x + hocbf22_x;
    for i = 1 : (yy-2)
        hocbf2_u[i, ((i-1)*nu+2*m+2)] = - (1 - dt * gamma2)^(i)*(gamma1-1/dt)*(abc[1, 1] * x0[1, 1] + abc[2, 1] * x0[2, 1] + abc[3, 1]);
    end
    hocbf_2 = hcat(hocbf2_x, hocbf2_u);
    return hocbf_2
end
    
function lhocbf2(abc, dt, gamma1, gamma2)
    """
    Create left side of 2nd order control barrier function (linearized) for iMPC
    :param abc: set of tangents
    :param dt: sampling time
    :param gamma1,gamma2: constant
    :return: left side of 2nd order control barrier function (linearized) for iMPC
    """
    _, yy = size(abc);
    lhocbf_2 = zeros((yy-2),1);
    for i = 1 : (yy-2)
        lhocbf_2[i, 1] = -abc[3, (i+2)]/dt-(gamma1-1/dt)*abc[3, (i+1)]+(1 - dt * gamma2)^(i)*abc[3, (1+1)]/dt;
    end
    return lhocbf_2
end

## Located Dynamical system
function approximateAx(x_0, dt, N, nx)
    """
    Approximate Ax
    :param x_0: (create_initial_states)
    :param dt: sampling time
    :param N: length of horizon
    :param nx,_: size(Bbar) 
    :return: Ax
    """
    x0 = x_0[:,1];
    Aprox = linearized_point_robot_A(x0, dt);
    Ax = kron(sparse(Matrix(1.0I, N+1, N+1)), -sparse(Matrix(1.0I, nx, nx))) + kron(spdiagm(1 => ones(N), 0 => zeros(N+1))', Aprox);
    for i = 1 : (N-1)
       x0 = x_0[:,i+1];
       Aprox = linearized_point_robot_A(x0, dt);
       Ax[nx*(i+1)+1:nx*(i+1)+nx,nx*i+1:nx*i+nx] = Aprox;
    end
    return Ax
end

function approximateBu(x_0, dt, N, nx, n_obs)
    """
    Approximate Bu
    :param x_0: (create_initial_states)
    :param dt: sampling time
    :param N: length of horizon
    :param nx,_: size(Bbar) 
    :param n_obs: number of obstacles
    :return: Bu
    """
    B_bar = create_Bbar(n_obs,dt)
    Bu = kron(vcat(spzeros(1,N),sparse(Matrix(1.0I, N, N))), B_bar)
    return Bu
end

function approximateCxu(x_0, u_0, dt, N, nx)
    """
    Approximate Cxu
    :param x_0: (create_initial_states)
    :param u_0: initial_input
    :param dt: sampling time
    :param N: length of horizon
    :param nx,_: size(Bbar) 
    :return: Cxu
    """
    Cx = zeros(N*nx, 1);
    for i = 1 : N
        u0 = u_0[:,i];
        x0 = x_0[:,i];
        x1 = x_0[:,i+1];
        CC = create_C(x0, x1, u0, dt);
        Cx[(i-1)*nx+1:(i-1)*nx+nx] = CC;
    end
    return Cx
end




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











































