using Plots
using FFMPEG
using MAT
using LinearAlgebra
using Random
import MeshCat as mc 
# using GeometryBasics

file = matopen("C:/MyWork/Đồ án tốt nghiệp/Toolbox/DHOCBFiMPC4DyEnv/problems/PointRobot/matfile/Data3.mat");
impc = read(file, "impc");
o1_impc = read(file, "o1_impc");
o2_impc = read(file, "o2_impc");
o3_impc = read(file, "o3_impc");
o4_impc = read(file, "o4_impc");

r_1 = read(file, "r_1");
r_2 = read(file, "r_2");
r_3 = read(file, "r_3");
r_4 = read(file, "r_4");

function create_point!(vis)
    mc.setobject!(vis[:start], mc.HyperRectangle(mc.Vec(-4.5,-0.5,0.0), mc.Vec(1,1,0.01)),mc.MeshPhongMaterial(color=colorant"pink"))
    mc.setobject!(vis[:end], mc.HyperRectangle(mc.Vec(3.5,-0.5,0.0), mc.Vec(1,1,0.01)),mc.MeshPhongMaterial(color=colorant"cyan"))
end

function create_pointrobot!(vis)
    mc.setobject!(vis[:cart], mc.Cylinder(mc.Point3f(0, 0, -0.1), mc.Point3f(0, 0, 0.1), 0.2),mc.MeshPhongMaterial(color = mc.RGBA(0.0,1.0,0.0,0.4)))
end

function update_pointrobot_transform!(vis,x)
    x_ro = x[1]
    y_ro = x[2]
    mc.settransform!(vis[:cart], mc.Translation([x_ro,y_ro,0.0]))
end

function create_obstacle!(vis)
    mc.setobject!(vis[:obs1], mc.Cylinder(mc.Point3f(0, 0, -0.1), mc.Point3f(0, 0, 0.1), 0.2),mc.MeshPhongMaterial(color=colorant"red"))
    mc.setobject!(vis[:obs2], mc.Cylinder(mc.Point3f(0, 0, -0.1), mc.Point3f(0, 0, 0.1), 0.2),mc.MeshPhongMaterial(color=colorant"red"))
    mc.setobject!(vis[:obs3], mc.Cylinder(mc.Point3f(0, 0, -0.1), mc.Point3f(0, 0, 0.1), 0.2),mc.MeshPhongMaterial(color=colorant"red"))
    mc.setobject!(vis[:obs4], mc.Cylinder(mc.Point3f(0, 0, -0.1), mc.Point3f(0, 0, 0.1), 0.2),mc.MeshPhongMaterial(color=colorant"red"))
end

function update_obstacle_transform!(vis,obs1,obs2,obs3,obs4)
    x_obs1 = obs1[1]
    y_obs1 = obs1[2]
    x_obs2 = obs2[1]
    y_obs2 = obs2[2]
    x_obs3 = obs3[1]
    y_obs3 = obs3[2]
    x_obs4 = obs4[1]
    y_obs4 = obs4[2]
    mc.settransform!(vis[:obs1], mc.Translation([x_obs1,y_obs1,0.0]))
    mc.settransform!(vis[:obs2], mc.Translation([x_obs2,y_obs2,0.0]))
    mc.settransform!(vis[:obs3], mc.Translation([x_obs3,y_obs3,0.0]))
    mc.settransform!(vis[:obs4], mc.Translation([x_obs4,y_obs4,0.0]))
end

dt = 0.1
vis = mc.Visualizer()
create_point!(vis)
create_pointrobot!(vis)
create_obstacle!(vis)
anim = mc.Animation(vis, fps=floor(Int,1/dt))
for k = 1:size(impc,2)-4
    mc.atframe(anim, k) do
        update_pointrobot_transform!(vis,impc[:,k])
        update_obstacle_transform!(vis,o1_impc[:,k],o2_impc[:,k],o3_impc[:,k],o4_impc[:,k])
    end
end
mc.setanimation!(vis, anim)
mc.render(vis)








