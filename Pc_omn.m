%%全向clc;clear all;
lambda_ppp=[0.005,0.01,0.02];
alpha=3;
R=200;
N0 = 1.38e-23*290*1e6*10;              % 噪声功率 (W)
P_c=0.1;
d_0=10;




%% Pc PPP 定向理论
theta_d=pi/6:0.1:2*pi/3;
Gt=2./(1-cos(theta_d./2));
Gr=Gt;
phi0=1;
A1=exp(-phi0/P_c./Gt./Gr.*d_0^(alpha)*N0);

B=lambda_ppp'*(theta_d.^2/2/pi);
dr=0.01; %r的取值间隔
r=0.01:dr:R; 
intg=sum(phi0*d_0^(alpha).*r.^(1-alpha)./(1+phi0*d_0^alpha.*r.^(-alpha))*dr);
A2=exp(-B.*intg);
Pc=A1.*A2;


%% Pc PPP 全向理论

r=0.01:dr:R; 
intg=sum(phi0*d_0^(alpha).*r.^(1-alpha)./(1+phi0*d_0^alpha.*r.^(-alpha))*dr);
A2_omn=exp(-lambda_ppp*2*pi.*intg);
A1_omn=exp(-d_0^(alpha)*N0);
Pc_omn=A1_omn*A2_omn;


%% Pc PPP 仿真
topology=5000;
gamma_dB = 0;              % 固定SINR阈值 0 dB
gamma_c = 10^(gamma_dB/10); % 1 SINR阈值 1


%% 仿真初始化
l_p=300;
En_ppp=(l_p*2)^2.*lambda_ppp;%IU个数期望
aa=zeros(1,topology);


%% 定义typical信道
h_top=exprnd(1,1,topology);%瑞利衰落
I_n_total=zeros(1,topology);
r_threshold=zeros(1,topology);


%% 全向仿真
%% antena参数

theta_d=2*pi;
Gt=1;
n_c=poissrnd(En_ppp,1,topology); 
for top=1:topology
                %% 节点坐标初始化        
                A=2*l_p*rand(2,n_c(top));
                x_c=A(1,:); %所有节点的坐标
                y_c=A(2,:); %所有节点的坐标
                n_xi=find (x_c>l_p-100 & x_c<l_p+100);
                n_yi=find (y_c>l_p-100 & y_c<l_p+100);
                n_i=intersect(n_xi(:),n_yi(:));
                x_c0=x_c(n_i(1)); %中间的一个点
                y_c0=y_c(n_i(1)); %中间的一个点
                x_j=x_c0;%接收点
                y_j=y_c0;%接收点
                x_c(n_i(1))=[];
                y_c(n_i(1))=[];            
                ddd=(x_c-x_j).^2+(y_c-y_j).^2; %节点离接收点的距离
                del=find(ddd>R^2);
                x_c(del)=[];%删去圆外的点
                y_c(del)=[];
                ddd(del)=[];
                n_c(top)=length(x_c);
                % plot(x_c,y_c,'ob','Markersize',5);hold on;
                % plot(x_j,y_j,'or');
                ddd=ddd.^(1/2);
                h_ci=exprnd(1,1,length(ddd));
                    I=P_c.*ddd.^(-alpha).*h_ci;
                    I_total(top)=sum(I);
                    r_threshold(top)= (P_c.*h_top(top)*Gt*Gt/(I_total(top)+N0)/gamma_c)^(1/alpha);
 end
            sim_ppp_a3=sum((d_0-r_threshold<=0))/topology;
