clc;
clear all;
close all;

a=0.1;%chieu cao pump m
L=5;%chieu dai pump m
x=[0:0.001:L]
zrx=a*sin(pi*x/L);
figure(1);plot(x,zrx);

V=12.5;
t=[0:0.001:L/V]
zrt=a*sin(pi*V*t/L);
zrt_dot=(a*pi*V/L)*cos(pi*V*t/L);
figure(2);plot(t,zrt);
figure(2);plot(t,zrt_dot);

