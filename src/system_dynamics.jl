

## point robot 
# Nonlinear system
function point_robot(x,u,dt)
    f_xu = [dt*x[4]*cos(x[3])+x[1];dt*x[4]*sin(x[3])+x[2];dt*u[1]+x[3];dt*u[2]+x[4]];
    return f_xu
end
# Linearized system
function linearized_point_robot_A(x0, dt)
    A = [1 0 -x0[4]*sin(x0[3])*dt cos(x0[3])*dt;0 1 x0[4]*cos(x0[3])*dt sin(x0[3])*dt;0 0 1 0;0 0 0 1];
    return A
end
function linearized_point_robot_B(dt)
    B = [0 0 0 0;0 0 0 0;dt 0 0 0;0 dt 0 0];
    return B
end
## quadrotor












