function [fit,RTF1,u1,SD1] = sus_cl_LQR_f(xval)

load xr_cos001_45.mat;
%xval=[1 1 1 1]*5000000;
%xval = [9765.38341828487,73666.8469278877,-1508.50354041579,0.021689725513]%A 2.1921

umax=900;%N
dt=0.001;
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
m1=900*an;m2 = 100*be;% kg; 
k1 = 40000; k2 = 100000;% N/m; 
c1 = 1000; c2 = 15;% Ns/m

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

%settling time
threshold = 0.1;
vi_tri_cuoi = find(abs(A(1,:)) > threshold, 1, 'last');
if isempty(vi_tri_cuoi)   
    ts = 0; % Nếu mảng rỗng (dao động luôn nhỏ hơn 0.1 ngay từ đầu)
else
    ts = vi_tri_cuoi * dt; % Thời gian bình ổn = số thứ tự * bước nhảy thời gian
end

SD=(D(1,:)-D(2,:)); %suspension deflection: x1-x2
SDd=V(1,:)-V(2,:); %suspension deflection velocity: x1d-x2d
RTF=k2*(D(2,:)-xr(1,:))/(g*(m1+m2));%Relative type force: k2*(x2-xr)/(g*(m1+m2));
TD=(D(2,:)-xr(1,:));%Tire deflection, x2-xr

RTF1=max(abs(RTF));
u1=max(abs(u(2000:5000)));
SD1=max(abs(SD));

%fit=max(abs(A(1,:)));
fit=max(abs(SD));
%fit = 1 * max(abs(A(1,:))) + 50 * max(abs(SD));
end