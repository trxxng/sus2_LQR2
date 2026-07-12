clc;clear all;close all;
load xr_cos01_45.mat;

dt=0.01;
n1=2;%DOF
T=5;
n2=1+T/dt;%Number of control loops
g=9.81;
m1=320; m2=40; k1=18000; k2=200000; c1 = 1000; c2 = 10;
f=zeros(n1,n2); kk=zeros(n1,n1); mm=zeros(n1,n1); cc=zeros(n1,n1);
mm(1,1)=m1;mm(2,2)=m2;
cc(1,1)=c1;cc(1,2)=-c1;cc(2,1)=-c1;cc(2,2)=c1+c2;
kk(1,1)=k1;kk(1,2)=-k1;kk(2,1)=-k1;kk(2,2)=k1+k2;
for i=1:T/dt+1
    f(2,i)=c2*xr(2,i)+k2*xr(1,i);
end

d0=zeros(n1,1);v0=zeros(n1,1);D=zeros(n1,T/dt+1);V=zeros(n1,T/dt+1);A=zeros(n1,T/dt+1);

D(:,1)=d0;V(:,1)=v0;

[nd,nd]=size(kk);
alfa=0.25;delta=0.5;%Average acceleration (trapezoidal) rule

b1 = dt*dt*0.5*(1-2*alfa);  b2 = (1-delta)*dt;
b3 = delta*dt;              b4 = alfa*dt*dt;

ns=T/dt;
a0=mm\(f(:,1)-cc*v0-kk*d0);A(:,1)=a0;
Keff = mm+b3*cc+b4*kk;
[L,U]=lu(Keff);

dnew=d0;    vnew=v0;    anew=a0;

for j = 1:ns;
    dold=dnew;      vold=vnew;      aold=anew;
    dpred=dold+dt*vold+b1*aold;     vpred=vold+b2*aold;
    reff=f(:,j+1)-cc*vpred-kk*dpred;
    y=L\reff;         anew=U\y;  dnew=dpred+b4*anew;  vnew=vpred+b3*anew;
    D(:,j+1)=dnew;V(:,j+1)=vnew;A(:,j+1)=anew;
end

SD=(D(1,:)-D(2,:)); %suspension deflection: x1-x2
SDd=V(1,:)-V(2,:); %suspension deflection velocity: x1d-x2d
RTF=k2*(D(2,:)-xr(1,:))/(g*(m1+m2));%Relative type force: k2*(x2-xr)/(g*(m1+m2));
TD=(D(2,:)-xr(1,:));%Tire deflection, x2-xr

t = dt*(0:n2-1);
figure(1);plot(t,A(1,:));
figure(2);plot(t,SD);
%figure(3);plot(t,RTF);
figure(4);plot(t,TD);

A=A';SD=SD';
