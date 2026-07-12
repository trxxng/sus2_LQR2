clc;
clear all;
close all;

n1=2;%DOF

g=9.81;%m/s^2
m1=973; m2=114; k1=42720; k2=101115; c1 = 1095; c2 = 14.6;
k1 = 40000; k2 = 100000;% N/m; 
c1 = 1000; c2 = 15;% Ns/m
kk=zeros(n1,n1); mm=zeros(n1,n1); cc=zeros(n1,n1);
mm(1,1)=m1;mm(2,2)=m2;
cc(1,1)=c1;cc(1,2)=-c1;cc(2,1)=-c1;cc(2,2)=c1+c2;
kk(1,1)=k1;kk(1,2)=-k1;kk(2,1)=-k1;kk(2,2)=k1+k2;
n=n1;
AA=zeros(2*n,2*n);
AA(1:n,1:n)=0;
AA(1:n,n+1:2*n)=diag(ones(1,n));
AA(n+1:2*n,1:n)=-inv(mm)*kk;
AA(n+1:2*n,n+1:2*n)=-inv(mm)*cc;

BB=zeros(2*n,1);
BB(3,1)=1/m1;B(4,1)=-1/m2;


