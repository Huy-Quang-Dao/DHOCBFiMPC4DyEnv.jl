

# point robot 
function point_robot(x,u,dt)
    f_xu = [dt*x[4]*cos(x[3])+x[1];dt*x[4]*sin(x[3])+x[2];dt*u[1]+x[3];dt*u[2]+x[4]];
    return f_xu
end
# function point_robot_features(x,u,dt)
#     n = 4;
#     m = 2;
#     return n,m
# end

# quadrotor












