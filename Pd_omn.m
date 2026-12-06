clc;clear all;
%% ====================== 鍙傛暟璁剧疆 ======================
alpha=3;
lambda_ppp=0.002;
lambda_w = 0.125;        %wavelength     
Ps = 0.1;         %transmit power                                  
R = 200;         %network radius       

T = 1e-6;           % Pulse duration        
eta = 0.01;        %  Duty cycle                   
D_detect = 5;              % 鍥哄畾妫?娴嬭窛绂?

%% noise power
Ts=290;
K=1.38*10^(-23);
Bs = 10e6;  
L=10^(10/10);
N0=Ts*K*Bs*L;

mu_mean = 10;
beta = 1000;

%% Pd PPP 瀹氬悜 鐞嗚??
theta_d=pi/6:0.1:2*pi/3;
Gt=2./(1-cos(theta_d./2));
Gr=Gt;
sigma = (2^(2*T*beta/eta) - 1) / (2*T*Bs);%sigma 涓?闂村彉閲? SINR闃堝??
ksi = (sigma * (4*pi)^3) / (Ps * lambda_w^2); %zeta 涓?闂村彉閲?

A1=exp(-ksi *D_detect^(2*alpha)*N0./Gt./Gr/mu_mean);

B=lambda_ppp'*(theta_d.^2/2/pi);
dr=0.01; %r鐨勫彇鍊奸棿闅?
r=0.01:dr:R; 
intg=sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha)./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*dr);
A2=exp(-B.*intg);
Pd_a3=A1.*A2;

%% Pd PPP 鍏ㄥ悜 鐞嗚??
theta_d=2*pi;
Gt=2./(1-cos(theta_d./2));
Gr=Gt;
sigma = (2^(2*T*beta/eta) - 1) / (2*T*Bs);%sigma 涓?闂村彉閲? SINR闃堝??
ksi = (sigma * (4*pi)^3) / (Ps * lambda_w^2); %zeta 涓?闂村彉閲?
A1_omn=exp(-ksi *D_detect^(2*alpha)*N0./Gt./Gr/mu_mean);
B=lambda_ppp'*(theta_d.^2/2/pi);
dr=0.01; %r鐨勫彇鍊奸棿闅?
r=0.01:dr:R; 
intg=sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha)./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*dr);
A2_omn=exp(-B.*intg);
Pd_a3_omn=A1_omn.*A2_omn;


%% Pd PPP 浠跨湡 瀹氬悜
topology=1000;

Ae=lambda_w^2*Gr/4/pi;
Dp=Ps*Gt/4/pi;

%% 浠跨湡鍒濆?嬪寲
l_p=300;
En_ppp=(l_p*2)^2.*lambda_ppp;%IU涓?鏁版湡鏈?
aa=zeros(1,topology);


%% 瀹氫箟typical淇￠亾
h_top=exprnd(1,1,topology);%鐟炲埄琛拌惤
I_n_total=zeros(1,topology);
r_threshold=zeros(1,topology);

%% 鍏ㄥ悜

%% 鍏ㄥ悜浠跨湡
%% antena鍙傛暟

Ae=lambda_w^2/4/pi;
Dp=Ps/4/pi;
n_c=poissrnd(En_ppp,1,topology); 
mu=exprnd(mu_mean,1,topology);
for top=1:topology
                %% 鑺傜偣鍧愭爣鍒濆?嬪寲        
                A=2*l_p*rand(2,n_c(top));
                x_c=A(1,:); %鎵?鏈夎妭鐐圭殑鍧愭爣
                y_c=A(2,:); %鎵?鏈夎妭鐐圭殑鍧愭爣
                n_xi=find (x_c>l_p-100 & x_c<l_p+100);
                n_yi=find (y_c>l_p-100 & y_c<l_p+100);
                n_i=intersect(n_xi(:),n_yi(:));
                x_c0=x_c(n_i(1)); %涓?闂寸殑涓?涓?鐐?
                y_c0=y_c(n_i(1)); %涓?闂寸殑涓?涓?鐐?
                x_j=x_c0;%鎺ユ敹鐐?
                y_j=y_c0;%鎺ユ敹鐐?
                x_c(n_i(1))=[];
                y_c(n_i(1))=[];            
                ddd=(x_c-x_j).^2+(y_c-y_j).^2; %鑺傜偣绂绘帴鏀剁偣鐨勮窛绂?
                del=find(ddd>R^2);
                x_c(del)=[];%鍒犲幓鍦嗗?栫殑鐐?
                y_c(del)=[];
                ddd(del)=[];
                n_c(top)=length(x_c);
                % plot(x_c,y_c,'ob','Markersize',5);hold on;
                % plot(x_j,y_j,'or');
                ddd=ddd.^(1/2);
                h_ci=exprnd(1,1,length(ddd));
                    I=Ae.*Dp*ddd.^(-alpha).*h_ci;
                    I_total(top)=sum(I);
                    r_threshold(top)= (Ps.*lambda_w^2 *mu(top)/(4*pi)^3/sigma/(I_total(top)+N0))^(1/2/alpha);
 end
            sim_ppp_omn=sum((D_detect-r_threshold<=0))/topology;




%% antena鍙傛暟

theta_d=pi/6:0.1:pi*2/3;
for lam=1:length(lambda_ppp)

    for iii=1:length(theta_d)
            G_t=2./(1-cos(theta_d(iii)/2));
            phi0=0:0.01:2*pi;%fixed position%
            phi=0:0.01:2*pi;
            l_phi0=length(phi0);
            
            g_t=zeros(l_phi0,length(phi));
            for m=1:l_phi0
                for i=m:m+ceil(theta_d(iii)*100)
                    if i<=l_phi0
                       g_t(m,i)=G_t; 
                    else
                       g_t(m,i-l_phi0)=G_t;
                    end       
                end
            end
            
            g_r=zeros(l_phi0,length(phi));
            for m=1:l_phi0
                for i=m:m+ceil(theta_d(iii)*100)
                    if i<=l_phi0
                       g_r(m,i)=G_t; 
                    else
                       g_r(m,i-l_phi0)=G_t;
                    end       
                end
            end
    
            angle_i=0.01;
            angle_j=pi+0.01;
     
            n_c=poissrnd(En_ppp(lam),1,topology); 
             mu=exprnd(mu_mean,1,topology);
            for top=1:topology
                %% 鑺傜偣鍧愭爣鍒濆?嬪寲        
                A=2*l_p*rand(2,n_c(top));
                x_c=A(1,:); %鎵?鏈夎妭鐐圭殑鍧愭爣
                y_c=A(2,:); %鎵?鏈夎妭鐐圭殑鍧愭爣
                n_xi=find (x_c>l_p-100 & x_c<l_p+100);
                n_yi=find (y_c>l_p-100 & y_c<l_p+100);
                n_i=intersect(n_xi(:),n_yi(:));
                x_c0=x_c(n_i(1)); %涓?闂寸殑涓?涓?鐐?
                y_c0=y_c(n_i(1)); %涓?闂寸殑涓?涓?鐐?
                x_j=x_c0;%鎺ユ敹鐐?
                y_j=y_c0;%鎺ユ敹鐐?
                x_c(n_i(1))=[];
                y_c(n_i(1))=[];            
                ddd=(x_c-x_j).^2+(y_c-y_j).^2; %鑺傜偣绂绘帴鏀剁偣鐨勮窛绂?
                del=find(ddd>R^2);
                x_c(del)=[];%鍒犲幓鍦嗗?栫殑鐐?
                y_c(del)=[];
                ddd(del)=[];
                n_c(top)=length(x_c);
                % plot(x_c,y_c,'ob','Markersize',5);hold on;
                % plot(x_j,y_j,'or');
                ddd=ddd.^(1/2);
                angle_ppp=2*pi*rand(1,n_c(top));
                GG_ppp=ones(1,n_c(top));
                k_ppp=(y_c-y_j)./(x_c-x_j);
                kk_ppp=atan(k_ppp);
                for i=1:n_c(top)
                       %% gains on interference from PPPs
                             if(x_j<x_c(i))
                                 if (y_j>=y_c(i))
                                     % BR鍥涜薄闄愶紝BT浜岃薄闄?
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+2*pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 else
                                     % BR涓?璞￠檺锛孊T涓夎薄闄?
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil(kk_ppp(i)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 end
                             elseif (x_j>x_c(i))
                                     if (y_j>=y_c(i))
                                        % BR涓夎薄闄愶紝BT涓?璞￠檺
                                         GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil(kk_ppp(i)*100));
                                     else
                                         % BR浜岃薄闄愶紝BT鍥涜薄闄?
                                        GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+2*pi)*100));
                                     end
                             end 
                end

                    h_ci=exprnd(1,1,length(ddd));
                    I=Ae.*Dp*ddd.^(-alpha).*h_ci.*GG_ppp;
                    I_total(top)=sum(I);
                    r_threshold(top)= (Ps.*lambda_w^2 *mu(top)*G_t*G_t/(4*pi)^3/sigma/(I_total(top)+N0))^(1/2/alpha);
            end
            sim_Pd_a3(lam,iii)=sum((D_detect-r_threshold<=0))/topology;

    end
end




plot(theta_d,Pd_a3(1,:));hold on;
plot(theta_d,Pd_a3(2,:));hold on;
plot(theta_d,Pd_a3(3,:));hold on;
plot(theta_d,sim_Pd_a3(1,:));hold on;
plot(theta_d,sim_Pd_a3(2,:));hold on;
plot(theta_d,sim_Pd_a3(3,:));hold on;