

## point robot 
# Nonlinear system
function point_robot(x,u,dt) # Relative degree m = 2
    f_xu = [dt*x[4]*cos(x[3])+x[1];dt*x[4]*sin(x[3])+x[2];dt*u[1]+x[3];dt*u[2]+x[4]];
    return f_xu
end
# Linearized system
function linearized_point_robot_A(x0, dt)  # nx = 4
    A = [1 0 -x0[4]*sin(x0[3])*dt cos(x0[3])*dt;0 1 x0[4]*cos(x0[3])*dt sin(x0[3])*dt;0 0 1 0;0 0 0 1];
    return A
end
function linearized_point_robot_B(dt) # nu_B = 2
    B = [0 0 ;0 0 ;dt 0 ;0 dt];
    return B
end
function create_Bbar(n_obs,dt) # Bbar : nx, nu, nx = 4, nu = nu_B + m*n_obs = 2 + 2*n_obs
    B = [0 0 ;0 0 ;dt 0 ;0 dt];
    tmp = zeros(4,2*n_obs);
    B = hcat(B,tmp);
    return B
end
function create_C(x0, x1, u0, dt)
    CC = [x0[4]*sin(x0[3])*x0[3]*dt-x0[4]*cos(x0[3])*dt+x1[1]-x0[1];-x0[4]*cos(x0[3])*x0[3]*dt-x0[4]*sin(x0[3])*dt+x1[2]-x0[2];-u0[1]*dt+x1[3]-x0[3];-u0[2]*dt+x1[4]-x0[4]];
    return CC
end




## quadrotor












