clc;clear all;
%% ====================== Parameter settings ======================
alpha=3;
lambda_ppp=[0.005,0.01,0.02];
lambda_w = 0.125;        %wavelength     
Ps = 0.1;         %transmit power                                  
R = 200;         %network radius       

T = 1e-6;           % Pulse duration        
eta = 0.01;        %  Duty cycle                   
D_detect = 10;              % fixed detection distance

%% noise power
Ts=290;
K=1.38*10^(-23);
Bs = 10e6;  
L=10^(10/10);
N0=Ts*K*Bs*L;

mu_mean = 10;
beta = 1000;

%% Pd PPP directional analysis (theory)
theta_d=[pi/6:0.1:2*pi/3,2*pi/3];
Gt=2./(1-cos(theta_d./2));
Gr=Gt;
sigma = (2^(2*T*beta/eta) - 1) / (2*T*Bs);%sigma: intermediate variable (SINR threshold)
ksi = (sigma * (4*pi)^3) / (Ps * lambda_w^2); %zeta: intermediate variable

A1=exp(-ksi *D_detect^(2*alpha)*N0./Gt./Gr/mu_mean);

B=lambda_ppp'*(theta_d.^2/2/pi);
dr=0.001; %r sampling interval
r=0.001:dr:R; 
intg=sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha)./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*dr);
A2=exp(-B.*intg);
Pd_a3=A1.*A2;

%% Pd PPP omnidirectional analysis (theory)
theta_d=2*pi;
Gt=2./(1-cos(theta_d./2));
Gr=Gt;
sigma = (2^(2*T*beta/eta) - 1) / (2*T*Bs);%sigma: intermediate variable (SINR threshold)
ksi = (sigma * (4*pi)^3) / (Ps * lambda_w^2); %zeta: intermediate variable
A1_omn=exp(-ksi *D_detect^(2*alpha)*N0./Gt./Gr/mu_mean);
B=lambda_ppp'*(theta_d.^2/2/pi);
dr=0.0001; %r sampling interval
r=0.0001:dr:R; 
intg=sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha)./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*dr);
A2_omn=exp(-B.*intg);
Pd_a3_omn=A1_omn.*A2_omn;


%% Pd PPP directional simulation
topology=5000;

Ae=lambda_w^2*Gr/4/pi;
Dp=Ps*Gt/4/pi;

%% Simulation initialization
l_p=300;
En_ppp=(l_p*2)^2.*lambda_ppp;%expected number of IUs
aa=zeros(1,topology);


%% Define the typical channel
h_top=exprnd(1,1,topology);%Rayleigh fading
I_n_total=zeros(1,topology);
r_threshold=zeros(1,topology);

%% omnidirectional

%% omnidirectional simulation
%% Antenna parameters

Ae=lambda_w^2/4/pi;
Dp=Ps/4/pi;
for lam=1:length(lambda_ppp)
    n_c=poissrnd(En_ppp(lam),1,topology); 
    mu=exprnd(mu_mean,1,topology);
    for top=1:topology
                    %% Initialize node coordinates        
                    A=2*l_p*rand(2,n_c(top));
                    x_c=A(1,:); %coordinates of all nodes
                    y_c=A(2,:); %coordinates of all nodes
                    n_xi=find (x_c>l_p-100 & x_c<l_p+100);
                    n_yi=find (y_c>l_p-100 & y_c<l_p+100);
                    n_i=intersect(n_xi(:),n_yi(:));
                    x_c0=x_c(n_i(1)); %a point in the middle
                    y_c0=y_c(n_i(1)); %a point in the middle
                    x_j=x_c0;%receiver location
                    y_j=y_c0;%receiver location
                    x_c(n_i(1))=[];
                    y_c(n_i(1))=[];            
                    ddd=(x_c-x_j).^2+(y_c-y_j).^2; %distance from node to receiver
                    del=find(ddd>R^2);
                    x_c(del)=[];%remove points outside the circle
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
            sim_ppp_omn_a3(lam,:)=sum((D_detect-r_threshold<=0))/topology;
end



%% Antenna parameters

theta_d=[pi/6:0.1:pi*2/3,2*pi/3];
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
                %% Initialize node coordinates        
                A=2*l_p*rand(2,n_c(top));
                x_c=A(1,:); %coordinates of all nodes
                y_c=A(2,:); %coordinates of all nodes
                n_xi=find (x_c>l_p-100 & x_c<l_p+100);
                n_yi=find (y_c>l_p-100 & y_c<l_p+100);
                n_i=intersect(n_xi(:),n_yi(:));
                x_c0=x_c(n_i(1)); %a point in the middle
                y_c0=y_c(n_i(1)); %a point in the middle
                x_j=x_c0;%receiver location
                y_j=y_c0;%receiver location
                x_c(n_i(1))=[];
                y_c(n_i(1))=[];            
                ddd=(x_c-x_j).^2+(y_c-y_j).^2; %distance from node to receiver
                del=find(ddd>R^2);
                x_c(del)=[];%remove points outside the circle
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
                                     % BR: fourth quadrant, BT: second quadrant
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+2*pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 else
                                     % BR: first quadrant, BT: third quadrant
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil(kk_ppp(i)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 end
                             elseif (x_j>x_c(i))
                                     if (y_j>=y_c(i))
                                        % BR: third quadrant, BT: first quadrant
                                         GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil(kk_ppp(i)*100));
                                     else
                                         % BR: second quadrant, BT: fourth quadrant
                                        GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+2*pi)*100));
                                     end
                             end 
                end

                    h_ci=exprnd(1,1,length(ddd));
                    I=Ps*lambda_w^2/(4*pi)^2*ddd.^(-alpha).*h_ci.*GG_ppp;
                    I_total(top)=sum(I);
                    r_threshold(top)= (Ps.*lambda_w^2 *mu(top)*G_t*G_t/(4*pi)^3/sigma/(I_total(top)+N0))^(1/2/alpha);
            end
            sim_Pd_a3(lam,iii)=sum((D_detect-r_threshold<=0))/topology;

    end
end


alpha=5;


%% Pd PPP directional analysis (theory)

% Recompute the directional antenna gains for the current beamwidth grid.
% (Gt and Gr may still contain the scalar omnidirectional gain from the
% preceding calculation.)
theta_d = [pi/6:0.1:pi*2/3,2*pi/3];
Gt = 2./(1-cos(theta_d./2));
Gr = Gt;
A1=exp(-ksi *D_detect^(2*alpha)*N0./Gt./Gr/mu_mean);

B=lambda_ppp'*(theta_d.^2/2/pi);
dr=0.01; %r sampling interval
r=0.01:dr:R; 
intg=sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha)./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*dr);
A2=exp(-B.*intg);
Pd_a5=A1.*A2;

 %% Pd PPP omnidirectional analysis (theory)
theta_d=2*pi;
Gt=2./(1-cos(theta_d./2));
Gr=Gt;
sigma = (2^(2*T*beta/eta) - 1) / (2*T*Bs);%sigma: intermediate variable (SINR threshold)
ksi = (sigma * (4*pi)^3) / (Ps * lambda_w^2); %zeta: intermediate variable
A1_omn=exp(-ksi *D_detect^(2*alpha)*N0./Gt./Gr/mu_mean);
B=lambda_ppp'*(theta_d.^2/2/pi);
dr=0.01; %r sampling interval
r=0.01:dr:R; 
intg=sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha)./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*dr);
A2_omn=exp(-B.*intg);
% Noise term A1_omn MUST be kept: for omnidirectional Gt=Gr=1 and alpha=5, A1_omn=exp(-3.779)=0.0228 (not negligible).
Pd_a5_omn=A1_omn.*A2_omn;


%% Pd PPP directional simulation
topology=5000;

Ae=lambda_w^2*Gr/4/pi;
Dp=Ps*Gt/4/pi;

%% Simulation initialization
l_p=300;
En_ppp=(l_p*2)^2.*lambda_ppp;%expected number of IUs
aa=zeros(1,topology);


%% Define the typical channel
h_top=exprnd(1,1,topology);%Rayleigh fading
I_n_total=zeros(1,topology);
r_threshold=zeros(1,topology);

%% omnidirectional

%% omnidirectional simulation
%% Antenna parameters

Ae=lambda_w^2/4/pi;
Dp=Ps/4/pi;
for lam=1:length(lambda_ppp)
    n_c=poissrnd(En_ppp(lam),1,topology); 
    mu=exprnd(mu_mean,1,topology);
    for top=1:topology
                    %% Initialize node coordinates        
                    A=2*l_p*rand(2,n_c(top));
                    x_c=A(1,:); %coordinates of all nodes
                    y_c=A(2,:); %coordinates of all nodes
                    n_xi=find (x_c>l_p-100 & x_c<l_p+100);
                    n_yi=find (y_c>l_p-100 & y_c<l_p+100);
                    n_i=intersect(n_xi(:),n_yi(:));
                    x_c0=x_c(n_i(1)); %a point in the middle
                    y_c0=y_c(n_i(1)); %a point in the middle
                    x_j=x_c0;%receiver location
                    y_j=y_c0;%receiver location
                    x_c(n_i(1))=[];
                    y_c(n_i(1))=[];            
                    ddd=(x_c-x_j).^2+(y_c-y_j).^2; %distance from node to receiver
                    del=find(ddd>R^2);
                    x_c(del)=[];%remove points outside the circle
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
                sim_ppp_omn_a5(lam,:)=sum((D_detect-r_threshold<=0))/topology;
end



%% Antenna parameters

theta_d=[pi/6:0.1:pi*2/3,2*pi/3];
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
                %% Initialize node coordinates        
                A=2*l_p*rand(2,n_c(top));
                x_c=A(1,:); %coordinates of all nodes
                y_c=A(2,:); %coordinates of all nodes
                n_xi=find (x_c>l_p-100 & x_c<l_p+100);
                n_yi=find (y_c>l_p-100 & y_c<l_p+100);
                n_i=intersect(n_xi(:),n_yi(:));
                x_c0=x_c(n_i(1)); %a point in the middle
                y_c0=y_c(n_i(1)); %a point in the middle
                x_j=x_c0;%receiver location
                y_j=y_c0;%receiver location
                x_c(n_i(1))=[];
                y_c(n_i(1))=[];            
                ddd=(x_c-x_j).^2+(y_c-y_j).^2; %distance from node to receiver
                del=find(ddd>R^2);
                x_c(del)=[];%remove points outside the circle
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
                                     % BR: fourth quadrant, BT: second quadrant
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+2*pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 else
                                     % BR: first quadrant, BT: third quadrant
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil(kk_ppp(i)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 end
                             elseif (x_j>x_c(i))
                                     if (y_j>=y_c(i))
                                        % BR: third quadrant, BT: first quadrant
                                         GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil(kk_ppp(i)*100));
                                     else
                                         % BR: second quadrant, BT: fourth quadrant
                                        GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+2*pi)*100));
                                     end
                             end 
                end

                    h_ci=exprnd(1,1,length(ddd));
                    I=Ps*lambda_w^2/(4*pi)^2*ddd.^(-alpha).*h_ci.*GG_ppp;
                    I_total(top)=sum(I);
                    r_threshold(top)= (Ps.*lambda_w^2 *mu(top)*G_t*G_t/(4*pi)^3/sigma/(I_total(top)+N0))^(1/2/alpha);
            end
            sim_Pd_a5(lam,iii)=sum((D_detect-r_threshold<=0))/topology;

    end
end

%% Comparison plot: alpha = 3 and alpha = 5 on one set of axes
% Keep all plotting code in this section so it can also be run separately
% once the theory and simulation results are present in the workspace.
fig_pd = figure('Color','w','Position',[100,100,1000,520]);
ax_main = axes('Parent',fig_pd,'Position',[0.07,0.14,0.57,0.80]);
hold(ax_main,'on'); box(ax_main,'on'); grid(ax_main,'on');

alpha3_color = [1,0,0];
alpha5_color = [0,0,1];
omni_colors = [alpha3_color;alpha5_color];
markers = {'o','s','^'};
theta_limits = [pi/6,2*pi/3];
theta_span = diff(theta_limits);

h_a3 = plot(ax_main,nan,nan,'-','Color',alpha3_color,'LineWidth',1.5, ...
    'DisplayName','Dir. Ana., \alpha = 3');
h_a5 = plot(ax_main,nan,nan,'--','Color',alpha5_color,'LineWidth',1.5, ...
    'DisplayName','Dir. Ana., \alpha = 5');
h_main_omn_a3 = plot(ax_main,nan,nan,'-.','Color',alpha3_color,'LineWidth',1.4, ...
    'DisplayName','Omn. Ana., \alpha = 3');
h_main_omn_a5 = plot(ax_main,nan,nan,':','Color',alpha5_color,'LineWidth',1.4, ...
    'DisplayName','Omn. Ana., \alpha = 5');
h_sim_a3 = gobjects(1,length(lambda_ppp));
h_sim_a5 = gobjects(1,length(lambda_ppp));

for lam = 1:length(lambda_ppp)
    marker = markers{lam};
    plot(ax_main,theta_d,Pd_a3(lam,:),'-','Color',alpha3_color, ...
        'LineWidth',1.5,'HandleVisibility','off');
    h_sim_a3(lam) = plot(ax_main,theta_d,sim_Pd_a3(lam,:),marker, ...
        'Color',alpha3_color,'MarkerFaceColor',alpha3_color,'MarkerSize',7, ...
        'LineWidth',1.0,'DisplayName',sprintf('Dir. Sim. \\alpha=3, \\lambda=%.4g',lambda_ppp(lam)));
    plot(ax_main,theta_d,Pd_a5(lam,:),'--','Color',alpha5_color, ...
        'LineWidth',1.5,'HandleVisibility','off');
    h_sim_a5(lam) = plot(ax_main,theta_d,sim_Pd_a5(lam,:),marker, ...
        'Color',alpha5_color,'MarkerFaceColor','none','MarkerSize',7, ...
        'LineWidth',1.0,'DisplayName',sprintf('Dir. Sim. \\alpha=5, \\lambda=%.4g',lambda_ppp(lam)));

    % Only omnidirectional theory is displayed; line style identifies alpha.
    plot(ax_main,theta_d,Pd_a3_omn(lam)*ones(size(theta_d)),'-.', ...
        'Color',alpha3_color,'LineWidth',1.4,'HandleVisibility','off');
    plot(ax_main,theta_d,Pd_a5_omn(lam)*ones(size(theta_d)),':', ...
        'Color',alpha5_color,'LineWidth',1.4,'HandleVisibility','off');
end

xlabel(ax_main,'Beamwidth of directional antennas');
ylabel(ax_main,'Detection probability');
xlim(ax_main,theta_limits); ylim(ax_main,[-0.01,1.4]);
xticks(ax_main,[pi/6,pi/4,pi/3,5*pi/12,pi/2,7*pi/12,2*pi/3]);
xticklabels(ax_main,{'\pi/6','\pi/4','\pi/3','5\pi/12','\pi/2','7\pi/12','2\pi/3'});
yticks(ax_main,0:0.1:1.4);
set(ax_main,'FontName','Times New Roman','FontSize',12,'TickLabelInterpreter','tex');
lgd_main = legend(ax_main,[h_a3,h_sim_a3,h_main_omn_a3, ...
    h_a5,h_sim_a5,h_main_omn_a5], ...
    'Location','northeast','NumColumns',2,'FontSize',9, ...
    'Interpreter','tex','AutoUpdate','off');

% Arrange all lambda labels on one horizontal row in the upper half.
% Search for a row clear of the curves and legend, and keep arrows off the
% legend and labels. All layout calculations use normalized axes coordinates.
drawnow;
lgd_main.Units = 'normalized';
main_position = ax_main.Position;
legend_position = lgd_main.Position;
legend_rect = [(legend_position(1:2)-main_position(1:2))./main_position(3:4), ...
    legend_position(3:4)./main_position(3:4)];
legend_rect = legend_rect+[-0.015,-0.015,0.03,0.03];
curve_x = (theta_d-theta_limits(1))/theta_span;
curve_y = [Pd_a3;Pd_a5;sim_Pd_a3;sim_Pd_a5];
arrow_fractions = linspace(0.06,0.34,length(lambda_ppp));
main_y_limits = ylim(ax_main);
curve_y = (curve_y-main_y_limits(1))/diff(main_y_limits);
n_lambda = length(lambda_ppp);
h_lambda = gobjects(1,n_lambda);
label_sizes = zeros(n_lambda,2);
target_x = zeros(1,n_lambda);
target_y_norm = zeros(n_lambda,2);
for lam = 1:n_lambda
    [~,arrow_index] = min(abs(theta_d - ...
        (theta_limits(1)+arrow_fractions(lam)*theta_span)));
    arrow_x = theta_d(arrow_index);
    target_y = [Pd_a3(lam,arrow_index),Pd_a5(lam,arrow_index)];
    target_x(lam) = (arrow_x-theta_limits(1))/theta_span;
    target_y_norm(lam,:) = (target_y-main_y_limits(1))/diff(main_y_limits);
    h_lambda(lam) = text(ax_main,0,0,sprintf('\\lambda = %.4g',lambda_ppp(lam)), ...
        'Units','normalized','FontName','Times New Roman','FontSize',11, ...
        'FontWeight','bold','HorizontalAlignment','center', ...
        'VerticalAlignment','middle','Interpreter','tex','Visible','off', ...
        'HandleVisibility','off');
end
drawnow;
for lam = 1:n_lambda
    label_extent = h_lambda(lam).Extent;
    label_sizes(lam,:) = label_extent(3:4)+[0.03,0.035];
end
label_spacing = max(label_sizes(:,1))+0.04;
row_span = (n_lambda-1)*label_spacing;
row_start_max = 0.98-label_sizes(end,1)/2-row_span;
best_score = inf;
best_labels = [];
for row_y = linspace(0.58,0.80,23)
    for row_start = linspace(max(0.12,label_sizes(1,1)/2+0.02),row_start_max,35)
        candidate_labels = [row_start+(0:n_lambda-1)'*label_spacing, ...
            row_y*ones(n_lambda,1)];
        label_rects = [candidate_labels-label_sizes/2,label_sizes];
        blocked_rects = [legend_rect;label_rects];
        overlaps = false;
        for lam = 1:n_lambda
            rect = label_rects(lam,:);
            if any(rect(1:2) < 0.02) || any(rect(1:2)+rect(3:4) > 0.98)
                overlaps = true;
                break;
            end
            for b = 1:size(blocked_rects,1)
                if b == lam+1
                    continue; % This label's arrows may start inside its own box.
                end
                obstacle = blocked_rects(b,:);
                if all(rect(1:2) < obstacle(1:2)+obstacle(3:4)) && ...
                        all(rect(1:2)+rect(3:4) > obstacle(1:2))
                    overlaps = true;
                    break;
                end
                % Test both arrow paths against the same blocked regions.
                path_t = linspace(0,1,80);
                path_x = candidate_labels(lam,1)+ ...
                    (target_x(lam)-candidate_labels(lam,1))*path_t;
                path_y = row_y+(target_y_norm(lam,:)'-row_y)*path_t;
                in_obstacle = path_x >= obstacle(1) & ...
                    path_x <= obstacle(1)+obstacle(3) & ...
                    path_y >= obstacle(2) & path_y <= obstacle(2)+obstacle(4);
                if any(in_obstacle(:))
                    overlaps = true;
                    break;
                end
            end
            if overlaps
                break;
            end
            samples = interp1(curve_x,curve_y.', ...
                linspace(rect(1),rect(1)+rect(3),30),'linear',nan);
            in_label = samples >= rect(2) & samples <= rect(2)+rect(4);
            if any(in_label(:))
                overlaps = true;
                break;
            end
        end
        if ~overlaps
            score = (row_y-0.70)^2+0.2*(row_start-0.38)^2;
            if score < best_score
                best_score = score;
                best_labels = candidate_labels;
            end
        end
    end
end
if isempty(best_labels)
    error('No clear upper row for lambda labels. Enlarge the figure or reduce FontSize.');
end
for lam = 1:n_lambda
    h_lambda(lam).Position = [best_labels(lam,:),0];
    h_lambda(lam).Visible = 'on';
    arrow_fig_x = main_position(1)+target_x(lam)*main_position(3);
    for target = 1:2
        direction = [target_x(lam),target_y_norm(lam,target)]-best_labels(lam,:);
        edge_fraction = min((label_sizes(lam,:)/2)./max(abs(direction),eps));
        start_xy = best_labels(lam,:)+edge_fraction*direction;
        start_fig = main_position(1:2)+start_xy.*main_position(3:4);
        arrow_fig_y = main_position(2)+target_y_norm(lam,target)*main_position(4);
        annotation(fig_pd,'arrow',[start_fig(1),arrow_fig_x], ...
            [start_fig(2),arrow_fig_y], ...
            'Color','k','LineWidth',0.8,'HeadLength',5,'HeadWidth',5);
    end
end

% Omnidirectional theory spans many decades; show it on a logarithmic axis.
ax_omni = axes('Parent',fig_pd,'Position',[0.73,0.42,0.24,0.50]);
hold(ax_omni,'on'); box(ax_omni,'on'); grid(ax_omni,'on');
set(ax_omni,'YScale','log','FontName','Times New Roman','FontSize',10, ...
    'TickLabelInterpreter','tex');
omni_theory = [Pd_a3_omn(:),Pd_a5_omn(:)];
omni_styles = {'-.',':'};
for lam = 1:length(lambda_ppp)
    for a = 1:2
        if omni_theory(lam,a) > 0
            plot(ax_omni,theta_d,omni_theory(lam,a)*ones(size(theta_d)), ...
                omni_styles{a},'Color',omni_colors(a,:),'LineWidth',1.5, ...
                'HandleVisibility','off');
        end
    end
end
positive_omni = omni_theory(:);
positive_omni = positive_omni(isfinite(positive_omni) & positive_omni > 0);
if isempty(positive_omni)
    ylim(ax_omni,[1e-6,1]);
    text(ax_omni,0.5,0.5,'All omnidirectional theory values are 0', ...
        'Units','normalized','HorizontalAlignment','center','FontSize',9);
else
    % Leave room above and below the extreme lines for their lambda labels.
    ylim(ax_omni,[10^(floor(log10(min(positive_omni)))-4), ...
        10^(ceil(log10(max(positive_omni)))+4)]);
end
xlim(ax_omni,theta_limits);
xticks(ax_omni,[pi/6,pi/3,pi/2,2*pi/3]);
xticklabels(ax_omni,{'\pi/6','\pi/3','\pi/2','2\pi/3'});
title(ax_omni,'Omnidirectional: zoom (log scale)','FontSize',11);
ylabel(ax_omni,'Detection probability');

% Direct lambda labels, without markers. Red labels sit above their lines;
% blue labels sit below, in a separate column, to separate nearby values.
drawnow;
omni_position = ax_omni.Position;
omni_log_limits = log10(ylim(ax_omni));
omni_label_x = [0.22,0.70];
for a = 1:2
    label_side = 3-2*a;
    for lam = 1:length(lambda_ppp)
        if omni_theory(lam,a) <= 0 || ~isfinite(omni_theory(lam,a))
            continue;
        end
        line_y = (log10(omni_theory(lam,a))-omni_log_limits(1))/diff(omni_log_limits);
        label_y = line_y+label_side*0.04;
        text(ax_omni,omni_label_x(a),label_y, ...
            sprintf('\\lambda = %.4g',lambda_ppp(lam)), ...
            'Units','normalized','Color',omni_colors(a,:), ...
            'FontName','Times New Roman','FontSize',10, ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'Interpreter','tex','HandleVisibility','off');
        arrow_x = omni_position(1)+omni_label_x(a)*omni_position(3);
        arrow_y = omni_position(2)+ ...
            [label_y-label_side*0.022,line_y]*omni_position(4);
        annotation(fig_pd,'arrow',[arrow_x,arrow_x],arrow_y, ...
            'Color',omni_colors(a,:),'LineWidth',0.8,'HeadLength',4,'HeadWidth',4);
    end
end

% Report only the theoretical omnidirectional probabilities.
for a = 1:2
    omni_text = {sprintf('Omn. Ana., \\alpha = %d:',2*a+1)};
    for lam = 1:length(lambda_ppp)
        omni_text{end+1} = sprintf('\\lambda = %.4g: %.2e', ...
            lambda_ppp(lam),omni_theory(lam,a));
    end
    annotation(fig_pd,'textbox',[0.71,0.17-(a-1)*0.115,0.27,0.105], ...
        'String',omni_text,'EdgeColor','none','Interpreter','tex', ...
        'FontName','Times New Roman','FontSize',9,'Color',omni_colors(a,:));
end
annotation(fig_pd,'arrow',[0.64,0.71],[0.16,0.45], ...
    'Color',[0.25,0.25,0.25],'LineWidth',1.2);
% Enlarge fonts by 25% relative to the sizes in the supplied plotting code.
% Capture original sizes first so parent updates cannot scale a child twice.
font_objects = findall(fig_pd,'-property','FontSize');
original_font_sizes = arrayfun(@(obj) obj.FontSize,font_objects);
for font_index = 1:numel(font_objects)
    font_objects(font_index).FontSize = 1.25*original_font_sizes(font_index);
end
% Leave the main axes active for interactive use after running the section.
set(fig_pd,'CurrentAxes',ax_main);
