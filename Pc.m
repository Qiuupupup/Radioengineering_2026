clc;clear all;
lambda_ppp=[0.005,0.01,0.02];
alpha=3;
R=200;
N0 = 1.38e-23*290*1e6*10;              % noise power (W)
P_c=0.1;
d_0=10;

%% Pc PPP omnidirectional analysis (theory)
dr=0.01; %rsampling interval
phi0=1;
r=0.01:dr:R; 
intg=sum(phi0*d_0^(alpha).*r.^(1-alpha)./(1+phi0*d_0^alpha.*r.^(-alpha))*dr);
A2_omn=exp(-lambda_ppp*2*pi.*intg);
A1_omn=exp(-phi0/P_c*d_0^(alpha)*N0);
Pc_omn_a3=A1_omn*A2_omn;


%% Pc PPP directional analysis (theory)
theta_d=[pi/6:0.1:2*pi/3,2*pi/3];
Gt=2./(1-cos(theta_d./2));
Gr=Gt;
phi0=1;
A1=exp(-phi0/P_c./Gt./Gr.*d_0^(alpha)*N0);

B=lambda_ppp'*(theta_d.^2/2/pi);
dr=0.01; %rsampling interval
r=0.01:dr:R; 
intg=sum(phi0*d_0^(alpha).*r.^(1-alpha)./(1+phi0*d_0^alpha.*r.^(-alpha))*dr);
A2=exp(-B.*intg);
Pc_a3=A1.*A2;



%% Pc PPP simulation
topology=5000;
gamma_dB = 0;              % fixed SINR threshold 0 dB
gamma_c = 10^(gamma_dB/10); % 1 SINR threshold 1


%% Simulation initialization
l_p=300;
En_ppp=(l_p*2)^2.*lambda_ppp;%IUexpected number of IUs
aa=zeros(1,topology);


%% Define the typical channel
h_top=exprnd(1,1,topology);%Rayleigh fading
I_n_total=zeros(1,topology);
r_threshold=zeros(1,topology);

%% omnidirectional simulation
%% Antenna parameters

theta_d=2*pi;
Gt=1;
for lam=1:length(lambda_ppp)
    n_c=poissrnd(En_ppp(lam),1,topology); 
    parfor top=1:topology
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
                        I=P_c.*ddd.^(-alpha).*h_ci;
                        I_total(top)=sum(I);
                        r_threshold(top)= (P_c.*h_top(top)*Gt*Gt/(I_total(top)+N0)/gamma_c)^(1/alpha);
     end
                sim_ppp_a3_omn(lam,:)=sum((d_0-r_threshold<=0))/topology;
end




%% Antenna parameters

theta_d=[pi/6:0.1:2*pi/3,2*pi/3];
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
            parfor top=1:topology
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
                                     % BRfourth quadrant, BT: second quadrant
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+2*pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 else
                                     % BRfirst quadrant, BT: third quadrant
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil(kk_ppp(i)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 end
                             elseif (x_j>x_c(i))
                                     if (y_j>=y_c(i))
                                        % BRthird quadrant, BT: first quadrant
                                         GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil(kk_ppp(i)*100));
                                     else
                                         % BRsecond quadrant, BT: fourth quadrant
                                        GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+2*pi)*100));
                                     end
                             end 
                end
               
                    h_ci=exprnd(1,1,length(ddd));
                    I=P_c.*ddd.^(-alpha).*h_ci.*GG_ppp;
                    I_total(top)=sum(I);
                    r_threshold(top)= (P_c.*h_top(top)*G_t*G_t/(I_total(top)+N0)/gamma_c)^(1/alpha);
            end
            sim_ppp_a3(lam,iii)=sum((d_0-r_threshold<=0))/topology;

    end
end



alpha=5;

%% Pc PPP omnidirectional analysis (theory)
phi0=1;
r=0.01:dr:R; 
intg=sum(phi0*d_0^(alpha).*r.^(1-alpha)./(1+phi0*d_0^alpha.*r.^(-alpha))*dr);
A2_omn=exp(-lambda_ppp*2*pi.*intg);
A1_omn=exp(-phi0/P_c*d_0^(alpha)*N0);
Pc_omn_a5=A1_omn*A2_omn;


%% Pc PPP directional analysis (theory)
theta_d=[pi/6:0.1:2*pi/3,2*pi/3];
Gt=2./(1-cos(theta_d./2));
Gr=Gt;
phi0=1;
A1=exp(-phi0/P_c./Gt./Gr.*d_0^(alpha)*N0);

B=lambda_ppp'*(theta_d.^2/2/pi);
dr=0.01; %rsampling interval
r=0.01:dr:R; 
intg=sum(phi0*d_0^(alpha).*r.^(1-alpha)./(1+phi0*d_0^alpha.*r.^(-alpha))*dr);
A2=exp(-B.*intg);
Pc_a5=A1.*A2;



%% Pc PPP simulation
gamma_dB = 0;              % fixed SINR threshold 0 dB
gamma_c = 10^(gamma_dB/10); % 1 SINR threshold 1


%% Simulation initialization
l_p=300;
En_ppp=(l_p*2)^2.*lambda_ppp;%IUexpected number of IUs
aa=zeros(1,topology);




%% Define the typical channel
h_top=exprnd(1,1,topology);%Rayleigh fading
I_n_total=zeros(1,topology);
r_threshold=zeros(1,topology);


%% omnidirectional simulation

theta_d=2*pi;
Gt=1;
for lam=1:length(lambda_ppp)
    n_c=poissrnd(En_ppp(lam),1,topology); 
    parfor top=1:topology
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
                        I=P_c.*ddd.^(-alpha).*h_ci;
                        I_total(top)=sum(I);
                        r_threshold(top)= (P_c.*h_top(top)*Gt*Gt/(I_total(top)+N0)/gamma_c)^(1/alpha);
     end
                sim_ppp_a5_omn(lam)=sum((d_0-r_threshold<=0))/topology;
end

%% Antenna parameters

theta_d=[pi/6:0.1:2*pi/3,2*pi/3];
for lam=1:length(lambda_ppp)

    for iii=1:length(theta_d)
            G_t=2./(1-cos(theta_d(iii)/2));
            phi00=0:0.01:2*pi;%fixed position%
            phi=0:0.01:2*pi;
            l_phi0=length(phi00);
            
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
            parfor top=1:topology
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
                                     % BRfourth quadrant, BT: second quadrant
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+2*pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 else
                                     % BRfirst quadrant, BT: third quadrant
                                     GG_ppp(i)=g_r(ceil(angle_j*100),ceil(kk_ppp(i)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+pi)*100));
                                 end
                             elseif (x_j>x_c(i))
                                     if (y_j>=y_c(i))
                                        % BRthird quadrant, BT: first quadrant
                                         GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil(kk_ppp(i)*100));
                                     else
                                         % BRsecond quadrant, BT: fourth quadrant
                                        GG_ppp(i)=g_r(ceil(angle_j*100),ceil((kk_ppp(i)+pi)*100))*g_t(ceil(angle_ppp(i)*100),ceil((kk_ppp(i)+2*pi)*100));
                                     end
                             end 
                end
               
                    h_ci=exprnd(1,1,length(ddd));
                    I=P_c.*ddd.^(-alpha).*h_ci.*GG_ppp;
                    I_total(top)=sum(I);
                    r_threshold(top)= (P_c.*h_top(top)*G_t*G_t/(I_total(top)+N0)/gamma_c)^(1/alpha);
            end
            sim_ppp_a5(lam,iii)=sum((d_0-r_threshold<=0))/topology;

    end
end

%% Comparison plot: directional and omnidirectional communication probability
fig_pc = figure('Color','w','Position',[100,100,1000,520]);
font_scale = 1.25; % Apply the final font sizes before measuring the layout.
ax_main = axes('Parent',fig_pc,'Position',[0.07,0.14,0.57,0.80]);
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
    plot(ax_main,theta_d,Pc_a3(lam,:),'-','Color',alpha3_color, ...
        'LineWidth',1.5,'HandleVisibility','off');
    h_sim_a3(lam) = plot(ax_main,theta_d,sim_ppp_a3(lam,:),marker, ...
        'Color',alpha3_color,'MarkerFaceColor',alpha3_color,'MarkerSize',7, ...
        'LineWidth',1.0,'DisplayName',sprintf('Dir. Sim., \\lambda=%.4g',lambda_ppp(lam)));
    plot(ax_main,theta_d,Pc_a5(lam,:),'--','Color',alpha5_color, ...
        'LineWidth',1.5,'HandleVisibility','off');
    h_sim_a5(lam) = plot(ax_main,theta_d,sim_ppp_a5(lam,:),marker, ...
        'Color',alpha5_color,'MarkerFaceColor','none','MarkerSize',7, ...
        'LineWidth',1.0,'DisplayName',sprintf('Dir. Sim., \\lambda=%.4g',lambda_ppp(lam)));

    % Omnidirectional simulation is intentionally omitted, as in pd - AI.m.
    plot(ax_main,theta_d,Pc_omn_a3(lam)*ones(size(theta_d)),'-.', ...
        'Color',alpha3_color,'LineWidth',1.4,'HandleVisibility','off');
    plot(ax_main,theta_d,Pc_omn_a5(lam)*ones(size(theta_d)),':', ...
        'Color',alpha5_color,'LineWidth',1.4,'HandleVisibility','off');
end

xlabel(ax_main,'Beamwidth of directional antennas');
ylabel(ax_main,'Communication probability');
xlim(ax_main,theta_limits); ylim(ax_main,[-0.01,1]);
xticks(ax_main,[pi/6,pi/4,pi/3,5*pi/12,pi/2,7*pi/12,2*pi/3]);
xticklabels(ax_main,{'\pi/6','\pi/4','\pi/3','5\pi/12','\pi/2','7\pi/12','2\pi/3'});
yticks(ax_main,0:0.1:1);
set(ax_main,'FontName','Times New Roman','FontSize',12*font_scale,'TickLabelInterpreter','tex');
legend_ax_a3 = axes('Parent',fig_pc,'Position',[0.001,0.001,0.005,0.005], ...
    'Color','none','Visible','off','HandleVisibility','off');
legend_ax_a5 = axes('Parent',fig_pc,'Position',[0.008,0.001,0.005,0.005], ...
    'Color','none','Visible','off','HandleVisibility','off');
hold(legend_ax_a3,'on');
hold(legend_ax_a5,'on');
h_a3_legend = gobjects(1,length(lambda_ppp)+2);
h_a5_legend = gobjects(1,length(lambda_ppp)+2);
h_a3_legend(1) = plot(legend_ax_a3,nan,nan,'-','Color',alpha3_color, ...
    'LineWidth',1.5,'DisplayName',h_a3.DisplayName);
h_a5_legend(1) = plot(legend_ax_a5,nan,nan,'--','Color',alpha5_color, ...
    'LineWidth',1.5,'DisplayName',h_a5.DisplayName);
for lam = 1:length(lambda_ppp)
    h_a3_legend(lam+1) = plot(legend_ax_a3,nan,nan,markers{lam}, ...
        'Color',alpha3_color,'MarkerFaceColor',alpha3_color,'MarkerSize',7, ...
        'LineWidth',1.0,'DisplayName',h_sim_a3(lam).DisplayName);
    h_a5_legend(lam+1) = plot(legend_ax_a5,nan,nan,markers{lam}, ...
        'Color',alpha5_color,'MarkerFaceColor','none','MarkerSize',7, ...
        'LineWidth',1.0,'DisplayName',h_sim_a5(lam).DisplayName);
end
h_a3_legend(end) = plot(legend_ax_a3,nan,nan,'-.','Color',alpha3_color, ...
    'LineWidth',1.4,'DisplayName',h_main_omn_a3.DisplayName);
h_a5_legend(end) = plot(legend_ax_a5,nan,nan,':','Color',alpha5_color, ...
    'LineWidth',1.4,'DisplayName',h_main_omn_a5.DisplayName);
lgd_a3 = legend(legend_ax_a3,h_a3_legend, ...
    'Location','none','NumColumns',1,'FontSize',9*font_scale, ...
    'Interpreter','tex','AutoUpdate','off');
lgd_a5 = legend(legend_ax_a5,h_a5_legend, ...
    'Location','none','NumColumns',1,'FontSize',9*font_scale, ...
    'Interpreter','tex','AutoUpdate','off');
lgd_a3.ItemTokenSize = [12,8];
lgd_a5.ItemTokenSize = [12,8];

% Keep all lambda labels on a clear, horizontal row in the upper half.
drawnow;
lgd_a3.Units = 'normalized';
lgd_a5.Units = 'normalized';
lgd_a3.Position = [0.075,0.73,0.19,0.20];
lgd_a5.Position = [0.355,0.73,0.19,0.20];
set([legend_ax_a3,legend_ax_a5],'Visible','off','XTick',[],'YTick',[], ...
    'XColor','none','YColor','none','Box','off','Color','none');
main_position = ax_main.Position;
legend_positions = [lgd_a3.Position;lgd_a5.Position];
legend_rect = [(legend_positions(:,1:2)-main_position(1:2))./main_position(3:4), ...
    legend_positions(:,3:4)./main_position(3:4)];
legend_rect = legend_rect+repmat([-0.015,-0.015,0.03,0.03],2,1);
curve_x = (theta_d-theta_limits(1))/theta_span;
curve_y = [Pc_a3;Pc_a5;sim_ppp_a3;sim_ppp_a5];
% Point to exposed communication curves, away from the top-right legend.
arrow_fractions = [0.06,0.60,0.45];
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
    target_y = [Pc_a3(lam,arrow_index),Pc_a5(lam,arrow_index)];
    target_x(lam) = (arrow_x-theta_limits(1))/theta_span;
    target_y_norm(lam,:) = (target_y-main_y_limits(1))/diff(main_y_limits);
    h_lambda(lam) = text(ax_main,0,0,sprintf('\\lambda = %.4g',lambda_ppp(lam)), ...
        'Units','normalized','FontName','Times New Roman','FontSize',11*font_scale, ...
        'FontWeight','bold','HorizontalAlignment','center', ...
        'VerticalAlignment','middle','Interpreter','tex','Visible','off', ...
        'HandleVisibility','off');
end
drawnow;
for lam = 1:n_lambda
    label_extent = h_lambda(lam).Extent;
    label_sizes(lam,:) = label_extent(3:4)+[0.015,0.02];
end
% Communication curves leave different gaps from the detection curves.
% Allow unequal horizontal spacing while keeping a common label height.
row_candidates = nchoosek(linspace(0.10,0.90,17),n_lambda);
best_score = inf;
best_labels = [];
for row_y = linspace(0.52,0.80,29)
    for candidate_row = 1:size(row_candidates,1)
        candidate_labels = [row_candidates(candidate_row,:)', ...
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
                    continue;
                end
                obstacle = blocked_rects(b,:);
                if all(rect(1:2) < obstacle(1:2)+obstacle(3:4)) && ...
                        all(rect(1:2)+rect(3:4) > obstacle(1:2))
                    overlaps = true;
                    break;
                end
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
            preferred_x = linspace(0.42,0.82,n_lambda)';
            score = (row_y-0.65)^2+0.05*sum((candidate_labels(:,1)-preferred_x).^2);
            if score < best_score
                best_score = score;
                best_labels = candidate_labels;
            end
        end
    end
end
if isempty(best_labels)
    % If no single row fits the communication data, use nearby upper-half
    % gaps and short arrows rather than covering curves with the labels.
    best_labels = zeros(n_lambda,2);
    blocked_rects = legend_rect;
    earlier_paths = zeros(0,2);
    for lam = 1:n_lambda
        best_score = inf;
        best_candidate = [];
        for candidate_y = linspace(0.52,0.72,21)
            for candidate_x = linspace(0.10,0.90,33)
                candidate = [candidate_x,candidate_y];
                rect = [candidate-label_sizes(lam,:)/2,label_sizes(lam,:)];
                if any(rect(1:2) < 0.02) || any(rect(1:2)+rect(3:4) > 0.98)
                    continue;
                end
                overlaps = any(all(rect(1:2) < blocked_rects(:,1:2)+blocked_rects(:,3:4),2) & ...
                    all(rect(1:2)+rect(3:4) > blocked_rects(:,1:2),2));
                if overlaps
                    continue;
                end
                crosses_earlier_arrow = any(all(earlier_paths >= rect(1:2) & ...
                    earlier_paths <= rect(1:2)+rect(3:4),2));
                samples = interp1(curve_x,curve_y.', ...
                    linspace(rect(1),rect(1)+rect(3),30),'linear',nan);
                if any(samples(:) >= rect(2) & samples(:) <= rect(2)+rect(4))
                    continue;
                end
                for point = 1:numel(theta_d)
                    tx = curve_x(point);
                    ty = curve_y([lam,n_lambda+lam],point);
                    path_t = linspace(0,1,80);
                    px = candidate_x+(tx-candidate_x)*path_t;
                    py = candidate_y+(ty-candidate_y)*path_t;
                    obstructed = false;
                    for b = 1:size(blocked_rects,1)
                        obstacle = blocked_rects(b,:);
                        inside = px >= obstacle(1) & px <= obstacle(1)+obstacle(3) & ...
                            py >= obstacle(2) & py <= obstacle(2)+obstacle(4);
                        if any(inside(:))
                            obstructed = true;
                            break;
                        end
                    end
                    if obstructed
                        continue;
                    end
                    score = (candidate_y-0.65)^2+ ...
                        0.05*(candidate_x-(0.15+0.30*(lam-1)))^2+ ...
                        0.02*sum((tx-candidate_x).^2+(ty-candidate_y).^2)+ ...
                        0.1*crosses_earlier_arrow;
                    if score < best_score
                        best_score = score;
                        best_candidate = candidate;
                        best_target_x = tx;
                        best_target_y = ty';
                    end
                end
            end
        end
        if isempty(best_candidate)
            best_candidate = [0.18+0.32*(lam-1),0.62];
            best_target_x = target_x(lam);
            best_target_y = target_y_norm(lam,:);
        end
        best_labels(lam,:) = best_candidate;
        target_x(lam) = best_target_x;
        target_y_norm(lam,:) = best_target_y;
        blocked_rects(end+1,:) = [best_candidate-label_sizes(lam,:)/2,label_sizes(lam,:)];
        path_t = linspace(0,1,80);
        px = best_candidate(1)+(best_target_x-best_candidate(1))*path_t;
        py = best_candidate(2)+(best_target_y'-best_candidate(2))*path_t;
        earlier_paths = [earlier_paths;repmat(px',2,1),reshape(py',[],1)];
    end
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
        annotation(fig_pc,'arrow',[start_fig(1),arrow_fig_x], ...
            [start_fig(2),arrow_fig_y], ...
            'Color','k','LineWidth',0.8,'HeadLength',5,'HeadWidth',5);
    end
end

% Omnidirectional analysis spans many decades, so show it on a log-scale zoom.
ax_omni = axes('Parent',fig_pc,'Position',[0.73,0.42,0.24,0.50]);
hold(ax_omni,'on'); box(ax_omni,'on'); grid(ax_omni,'on');
set(ax_omni,'YScale','log','FontName','Times New Roman','FontSize',10*font_scale, ...
    'TickLabelInterpreter','tex');
omni_analysis = [Pc_omn_a3(:),Pc_omn_a5(:)];
omni_styles = {'-.',':'};
for lam = 1:length(lambda_ppp)
    for a = 1:2
        if omni_analysis(lam,a) > 0
            plot(ax_omni,theta_d,omni_analysis(lam,a)*ones(size(theta_d)), ...
                omni_styles{a},'Color',omni_colors(a,:),'LineWidth',1.5, ...
                'HandleVisibility','off');
        end
    end
end
positive_omni = omni_analysis(:);
positive_omni = positive_omni(isfinite(positive_omni) & positive_omni > 0);
if isempty(positive_omni)
    ylim(ax_omni,[1e-6,1]);
    text(ax_omni,0.5,0.5,'All omnidirectional analysis values are 0', ...
        'Units','normalized','HorizontalAlignment','center','FontSize',9*font_scale);
else
    ylim(ax_omni,[10^(floor(log10(min(positive_omni)))-4), ...
        10^(ceil(log10(max(positive_omni)))+4)]);
end
xlim(ax_omni,theta_limits);
xticks(ax_omni,[pi/6,pi/3,pi/2,2*pi/3]);
xticklabels(ax_omni,{'\pi/6','\pi/3','\pi/2','2\pi/3'});
title(ax_omni,'Omnidirectional: zoom (log scale)','FontSize',11*font_scale);
ylabel(ax_omni,'Communication probability');

% Identify lambda values directly without markers.
drawnow;
omni_position = ax_omni.Position;
omni_log_limits = log10(ylim(ax_omni));
omni_label_x = [0.22,0.70];
for a = 1:2
    label_side = 3-2*a;
    for lam = 1:length(lambda_ppp)
        if omni_analysis(lam,a) <= 0 || ~isfinite(omni_analysis(lam,a))
            continue;
        end
        line_y = (log10(omni_analysis(lam,a))-omni_log_limits(1))/diff(omni_log_limits);
        label_y = line_y+label_side*0.04;
        text(ax_omni,omni_label_x(a),label_y, ...
            sprintf('\\lambda = %.4g',lambda_ppp(lam)), ...
            'Units','normalized','Color',omni_colors(a,:), ...
            'FontName','Times New Roman','FontSize',10*font_scale, ...
            'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'Interpreter','tex','HandleVisibility','off');
        arrow_x = omni_position(1)+omni_label_x(a)*omni_position(3);
        arrow_y = omni_position(2)+ ...
            [label_y-label_side*0.022,line_y]*omni_position(4);
        annotation(fig_pc,'arrow',[arrow_x,arrow_x],arrow_y, ...
            'Color',omni_colors(a,:),'LineWidth',0.8,'HeadLength',4,'HeadWidth',4);
    end
end

% List exact omnidirectional analytical probabilities below the zoom.
for a = 1:2
    omni_text = {sprintf('Omn. Ana., \\alpha = %d:',2*a+1)};
    for lam = 1:length(lambda_ppp)
        omni_text{end+1} = sprintf('\\lambda = %.4g: %.2e', ...
            lambda_ppp(lam),omni_analysis(lam,a));
    end
    annotation(fig_pc,'textbox',[0.73,0.21-(a-1)*0.18,0.26,0.16], ...
        'String',omni_text,'EdgeColor','none','Interpreter','tex', ...
        'FontName','Times New Roman','FontSize',9*font_scale,'Color',omni_colors(a,:), ...
        'Margin',0);
end
% Circle the omnidirectional lines near the right edge of the main axes.
% Use pixel dimensions so the outline is circular on this rectangular figure.
figure_pixels = getpixelposition(fig_pc);
figure_size = figure_pixels(3:4);
main_position = ax_main.Position;
main_y_limits = ylim(ax_main);
omni_values = omni_analysis(isfinite(omni_analysis));
if isempty(omni_values)
    omni_values = 0;
end
omni_y_range = [min(omni_values),max(omni_values)];
circle_y_range = main_position(2)+(omni_y_range-main_y_limits(1)) ...
    /diff(main_y_limits)*main_position(4);
circle_radius_pixels = max(18,diff(circle_y_range)*figure_size(2)/2+4);
circle_radius = circle_radius_pixels./figure_size;
circle_center = [main_position(1)+main_position(3)-circle_radius(1)-0.003, ...
    mean(circle_y_range)];
annotation(fig_pc,'ellipse',[circle_center-circle_radius,2*circle_radius], ...
    'Color',[0.25,0.25,0.25],'LineWidth',1.2,'FaceColor','none');

% Start the connector at the circle boundary and point toward the zoom.
zoom_target = [omni_position(1)-0.02,omni_position(2)+0.03];
connector_direction_pixels = (zoom_target-circle_center).*figure_size;
connector_start = circle_center+circle_radius_pixels ...
    *connector_direction_pixels/norm(connector_direction_pixels)./figure_size;
annotation(fig_pc,'arrow',[connector_start(1),zoom_target(1)], ...
    [connector_start(2),zoom_target(2)], ...
    'Color',[0.25,0.25,0.25],'LineWidth',1.2);

set(fig_pc,'CurrentAxes',ax_main);
