clc;
clear all;
close all;

tic
tic
dt=0.01;
n1=2;%DOF
T=5;
n2=1+T/dt;%Number of control loops

a=0.1;%chieu cao pump m
L=5;%chieu dai pump m
V=45/3.6;%van toc xe 12.5 m/s = 45 km/h
n3=round((L/V)/dt)+1;
t = dt*(0:n2-1);
xr = zeros(n1,n2);%d(1,:): xr; d(2,:): xr dot
 
for i=1:n3 
    xr(1,i)=0.5*a*(1-cos(2*pi*V*t(i)/L));
    xr(2,i)=pi*a*(V/L)*sin(2*pi*V*t(i)/L);
end
toc

figure(1);plot(t,xr(1,:));
figure(2);plot(t,xr(2,:));

save xr_cos001_45.mat
%save xr_cos001_54.mat
