clc; clear;

%% Directional detection and communication probability comparison (alpha = 3)
alpha = 3;
lambda_ppp = [0.005,0.01,0.02];
theta_d = pi/6:0.1:2*pi/3+0.1;

%% Detection probability: directional analytical result
lambda_w = 0.125;
Ps = 0.1;
R = 200;
T = 1e-6;
eta = 0.01;
D_detect = 10;
Ts = 290;
K = 1.38e-23;
Bs = 10e6;
L = 10^(10/10);
N0_detect = Ts*K*Bs*L;
mu_mean = 10;
beta = 1000;

Gt = 2./(1-cos(theta_d./2));
sigma = (2^(2*T*beta/eta)-1)/(2*T*Bs);
ksi = sigma*(4*pi)^3/(Ps*lambda_w^2);
pd_noise = exp(-ksi*D_detect^(2*alpha)*N0_detect./Gt.^2/mu_mean);
r = 0.01:0.01:R;
pd_integral = sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha) ...
    ./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*0.01);
Pd_a3 = pd_noise.*exp(-(lambda_ppp'*(theta_d.^2/(2*pi)))*pd_integral);

%% Communication probability: directional analytical result
N0_comm = Ts*K*1e6*L;   % N_C = k*T_s*B_C*L, B_C = 1 MHz
P_c = 0.1;
d_0 = 10;
phi0 = 1;
pc_noise = exp(-phi0/P_c./Gt.^2*d_0^alpha*N0_comm);
pc_integral = sum(phi0*d_0^alpha.*r.^(1-alpha) ...
    ./(1+phi0*d_0^alpha.*r.^(-alpha))*0.01);
Pc_a3 = pc_noise.*exp(-(lambda_ppp'*(theta_d.^2/(2*pi)))*pc_integral);

%% Directional simulations extracted from pd - AI.m and pc.m
topology_pd = 5000;
topology_pc = 5000;
sim_Pd_a3 = simulate_directional_detection(lambda_ppp,theta_d,alpha,R, ...
    lambda_w,Ps,sigma,N0_detect,mu_mean,D_detect,topology_pd);
sim_Pc_a3 = simulate_directional_communication(lambda_ppp,theta_d,alpha,R, ...
    P_c,N0_comm,d_0,topology_pc);

%% Comparison plot
fig_pc_pd = figure('Color','w','Position',[100,100,900,600]);
ax = axes('Parent',fig_pc_pd);
hold(ax,'on'); box(ax,'on'); grid(ax,'on');

lambda_colors = [1,0,0; 0,0,1; 0.50,0,0.75];
lambda_markers = {'o','s','^'};
h_legend = gobjects(1,2*length(lambda_ppp));
for lam = 1:length(lambda_ppp)
    color = lambda_colors(lam,:);
    marker = lambda_markers{lam};
    h_legend(lam) = plot(ax,nan,nan,['-',marker], ...
        'Color',color,'MarkerEdgeColor',color,'MarkerFaceColor',color, ...
        'LineWidth',1.4,'MarkerSize',6, ...
        'DisplayName',sprintf('P_{D}, \\lambda = %.4g',lambda_ppp(lam)));
    plot(ax,theta_d,Pd_a3(lam,:),'-','Color',color,'LineWidth',1.4, ...
        'HandleVisibility','off');
    plot(ax,theta_d,sim_Pd_a3(lam,:),marker,'Color',color, ...
        'MarkerFaceColor',color,'MarkerSize',6,'LineWidth',1.0, ...
        'HandleVisibility','off');

    h_legend(lam+length(lambda_ppp)) = plot(ax,nan,nan,['--',marker], ...
        'Color',color,'MarkerEdgeColor',color,'MarkerFaceColor','w', ...
        'LineWidth',1.4,'MarkerSize',6, ...
        'DisplayName',sprintf('P_{C}, \\lambda = %.4g',lambda_ppp(lam)));
    plot(ax,theta_d,Pc_a3(lam,:),'--','Color',color,'LineWidth',1.4, ...
        'HandleVisibility','off');
    plot(ax,theta_d,sim_Pc_a3(lam,:),marker,'Color',color, ...
        'MarkerFaceColor','w','MarkerSize',6,'LineWidth',1.0, ...
        'HandleVisibility','off');
end

xlabel(ax,'Beamwidth of directional antennas');
ylabel(ax,'Probability');
xlim(ax,[pi/6,2*pi/3]); ylim(ax,[0,1]);
xticks(ax,[pi/6,pi/4,pi/3,5*pi/12,pi/2,7*pi/12,2*pi/3]);
xticklabels(ax,{'\pi/6','\pi/4','\pi/3','5\pi/12','\pi/2','7\pi/12','2\pi/3'});
yticks(ax,0:0.1:1);
set(ax,'FontName','Times New Roman','FontSize',15,'TickLabelInterpreter','tex');
legend(ax,h_legend(1:length(lambda_ppp)),'Location','southwest','NumColumns',1, ...
    'FontName','Times New Roman','FontSize',11,'Interpreter','tex');

legend_ax = axes('Parent',fig_pc_pd,'Position',ax.Position, ...
    'Color','none','Visible','off','HandleVisibility','off');
hold(legend_ax,'on');
h_pc_legend = gobjects(1,length(lambda_ppp));
for lam = 1:length(lambda_ppp)
    color = lambda_colors(lam,:);
    marker = lambda_markers{lam};
    h_pc_legend(lam) = plot(legend_ax,nan,nan,['--',marker], ...
        'Color',color,'MarkerEdgeColor',color,'MarkerFaceColor','w', ...
        'LineWidth',1.4,'MarkerSize',6, ...
        'DisplayName',sprintf('P_{C}, \\lambda = %.4g',lambda_ppp(lam)));
end
legend(legend_ax,h_pc_legend,'Location','southeast','NumColumns',1, ...
    'FontName','Times New Roman','FontSize',11,'Interpreter','tex');

%% Local simulation functions
function sim_pd = simulate_directional_detection(lambda_ppp,theta_d,alpha,R, ...
        lambda_w,Ps,sigma,N0,mu_mean,D_detect,topology)
l_p = 300;
expected_nodes = (2*l_p)^2*lambda_ppp;
sim_pd = zeros(length(lambda_ppp),length(theta_d));
for lam = 1:length(lambda_ppp)
    for beam = 1:length(theta_d)
        G_t = 2/(1-cos(theta_d(beam)/2));
        n_c = poissrnd(expected_nodes(lam),1,topology);
        mu = exprnd(mu_mean,1,topology);
        r_threshold = zeros(1,topology);
        parfor top = 1:topology
            [distances,gains] = directional_interferers(n_c(top),l_p,R,G_t);
            fading = exprnd(1,1,length(distances));
            interference = sum(Ps*lambda_w^2/(4*pi)^2*distances.^(-alpha).*fading.*gains);
            r_threshold(top) = (Ps*lambda_w^2*mu(top)*G_t^2 ...
                /(4*pi)^3/sigma/(interference+N0))^(1/(2*alpha));
        end
        sim_pd(lam,beam) = mean(D_detect <= r_threshold);
    end
end
end

function sim_pc = simulate_directional_communication(lambda_ppp,theta_d,alpha,R, ...
        P_c,N0,d_0,topology)
l_p = 300;
expected_nodes = (2*l_p)^2*lambda_ppp;
gamma_c = 1;
sim_pc = zeros(length(lambda_ppp),length(theta_d));
for lam = 1:length(lambda_ppp)
    for beam = 1:length(theta_d)
        G_t = 2/(1-cos(theta_d(beam)/2));
        n_c = poissrnd(expected_nodes(lam),1,topology);
        desired_fading = exprnd(1,1,topology);
        r_threshold = zeros(1,topology);
        parfor top = 1:topology
            [distances,gains] = directional_interferers(n_c(top),l_p,R,G_t);
            fading = exprnd(1,1,length(distances));
            interference = sum(P_c*distances.^(-alpha).*fading.*gains);
            r_threshold(top) = (P_c*desired_fading(top)*G_t^2 ...
                /(interference+N0)/gamma_c)^(1/alpha);
        end
        sim_pc(lam,beam) = mean(d_0 <= r_threshold);
    end
end
end

function [distances,gains] = directional_interferers(node_count,l_p,R,G_t)
% Generate the same sector-antenna interference geometry used by both scripts.
points = 2*l_p*rand(2,node_count);
central = find(points(1,:)>l_p-100 & points(1,:)<l_p+100 ...
    & points(2,:)>l_p-100 & points(2,:)<l_p+100,1);
if isempty(central)
    central = 1;
end
receiver = points(:,central);
points(:,central) = [];
offsets = points-receiver;
distances = sqrt(sum(offsets.^2,1));
inside = distances <= R;
offsets = offsets(:,inside);
distances = distances(inside);

receiver_direction = atan2(offsets(2,:),offsets(1,:));
transmitter_boresight = 2*pi*rand(1,length(distances));
transmitter_direction = atan2(-offsets(2,:),-offsets(1,:));
beamwidth = 2*acos(1-2/G_t);
receiver_gain = G_t*(abs(wrap_to_pi(receiver_direction-pi)) <= beamwidth/2);
transmitter_gain = G_t*(abs(wrap_to_pi(transmitter_direction-transmitter_boresight)) <= beamwidth/2);
gains = receiver_gain.*transmitter_gain;
end

function wrapped = wrap_to_pi(angle)
wrapped = mod(angle+pi,2*pi)-pi;
end
