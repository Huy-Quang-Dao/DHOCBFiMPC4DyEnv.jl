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
    return lhocbf_1
end




































