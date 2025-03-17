


function dynamical_system(x,u,dt)
    f_xu = [dt*x[4]*cos(x[3])+x[1];dt*x[4]*sin(x[3])+x[2];dt*u[1]+x[3];dt*u[2]+x[4]];
end
