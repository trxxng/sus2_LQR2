clc;
clear all;
close all;
tic

load xr_cos01_45.mat;
%fval = 2.32203110907594 A 1500
%xval = [39264495.2752538 1044250725.02311 150001534.3043 10714633.6917492] 
%fval = 2.47991123151462 A 1500 u1=50
%xval = [13623848.5847312 184317510.753306 108262404.3394 2286860.35368598] 

%fval = 3.47919272231072
 xval = [4137.05303508117 345162.887343604] 
%fval = 0.0740082267840075
 xval = [65.1230997914825 345396.195845978]

umax=915;%N

dt=0.01;
%dt=0.0005;
n1=2;%DOF
T=5;
n2=1+T/dt;%Number of control loops

an=1;be=1;%w1=an;w2=be
%an=1.1;be=1.1;
%an=1.1;be=0.9;
%an=0.9;be=1.1;
%an=0.9;be=0.9;

g=9.81;%m/s^2
%m1=973*an; m2=114*be; k1=42720; k2=101115; c1 = 1095; c2 = 14.6;
m1=320*an; m2=40*be; k1=18000; k2=200000; c1 = 1000; c2 = 10;

f=zeros(n1,n2); kk=zeros(n1,n1); mm=zeros(n1,n1); cc=zeros(n1,n1);

mm(1,1)=m1;mm(2,2)=m2;
cc(1,1)=c1;cc(1,2)=-c1;cc(2,1)=-c1;cc(2,2)=c1+c2;
kk(1,1)=k1;kk(1,2)=-k1;kk(2,1)=-k1;kk(2,2)=k1+k2;
n=n1;
A=zeros(2*n,2*n);
A(1:n,1:n)=0;
A(1:n,n+1:2*n)=diag(ones(1,n));
A(n+1:2*n,1:n)=-inv(mm)*kk;
A(n+1:2*n,n+1:2*n)=-inv(mm)*cc;

B=zeros(2*n,1);
B(3,1)=1/m1;B(4,1)=1/m2;

Q=[xval(1) -xval(1) 0 0;
    -xval(1) xval(1) 0 0;
    0 0 xval(2) -xval(2);
    0 0 -xval(2) xval(2)];
% Q=[xval(1) 0 0 0;
%     0 0 0 0;
%     0 0 0 0;
%     0 0 0 0];

R=1;
KK = lqr(A,B,Q,R);

for i=1:T/dt+1
    f(2,i)=c2*xr(2,i)+k2*xr(1,i);
end

x1_1=zeros(T/dt+1,1);x1_2=zeros(T/dt+1,1);%x1 & x2
x2_1=zeros(T/dt+1,1);x2_2=zeros(T/dt+1,1);%x1dot & x2dot
y1=zeros(T/dt+1,1);y2=zeros(T/dt+1,1);%x1-x2 & x1dot-x2dot
u=zeros(T/dt+1,1);

d0=zeros(n1,1);v0=zeros(n1,1);D=zeros(n1,T/dt+1);V=zeros(n1,T/dt+1);A=zeros(n1,T/dt+1);

D(:,1)=d0;V(:,1)=v0;

[nd,nd]=size(kk);
alfa=0.25;delta=0.5;%Average acceleration (trapezoidal) rule
%alfa=1/6;delta=0.5;%Linear acceleration
%alfa=0;delta=0.5;%Central difference

b1 = dt*dt*0.5*(1-2*alfa);  b2 = (1-delta)*dt;
b3 = delta*dt;              b4 = alfa*dt*dt;

ns=T/dt;
a0=mm\(f(:,1)-cc*v0-kk*d0);A(:,1)=a0;
Keff = mm+b3*cc+b4*kk;
[L,U]=lu(Keff);

dnew=d0;    vnew=v0;    anew=a0;

x1_1(1)=d0(1);x1_2(1)=v0(1);
x2_1(1)=d0(2);x2_2(1)=v0(2);

for j = 1:ns;
    y1(j)=x1_1(j);
    y2(j)=x2_1(j);
    y3(j)=x1_2(j);
    y4(j)=x2_2(j);
    u(j)=-KK*[y1(j) y2(j) y3(j) y4(j)]';

    if u(j)>umax
        u(j)=umax;
    end
    
    if u(j)<-umax
        u(j)=-umax;
    end
    
    %u(j)=0;
    
    f(1,j+1)=f(1,j+1)+u(j);
    f(2,j+1)=f(2,j+1)-u(j);
    
    dold=dnew;      vold=vnew;      aold=anew;
    dpred=dold+dt*vold+b1*aold;     vpred=vold+b2*aold;
    reff=f(:,j+1)-cc*vpred-kk*dpred;
    y=L\reff;         anew=U\y;  dnew=dpred+b4*anew;  vnew=vpred+b3*anew;
    D(:,j+1)=dnew;V(:,j+1)=vnew;A(:,j+1)=anew;
    
    x1_1(j+1)=dnew(1); x1_2(j+1)=vnew(1);
    x2_1(j+1)=dnew(2);x2_2(j+1)=vnew(2);

end

toc

SD=(D(1,:)-D(2,:)); %suspension deflection: x1-x2
SDd=V(1,:)-V(2,:); %suspension deflection velocity: x1d-x2d
RTF=k2*(D(2,:)-xr(1,:))/(g*(m1+m2));%Relative type force: k2*(x2-xr)/(g*(m1+m2));
TD=(D(2,:)-xr(1,:));%Tire deflection, x2-xr

RTF1 = max(abs(RTF));
SD1  = max(abs(SD));
u1=max(abs(u(200:500)));

uav=0;
for i=1:T/dt+1
    uav=uav+(1/T)*abs(u(i))*dt/umax;
end

kq1=[max(abs(A(1,:))) max(abs(SD)) max(abs(TD)) max(abs(RTF)) max(abs(D(1,:))) max(abs(u)) uav]' %0.0980    1.1392

t = dt*(0:n2-1);
figure(1);plot(t,A(1,:));
figure(2);plot(t,SD);
figure(3);plot(t,RTF);
figure(4);plot(t,TD);
figure(5);plot(t,u);

A=A';SD=SD';D=D';xr=xr';RTF=RTF';TD=TD';SDd=SDd';

