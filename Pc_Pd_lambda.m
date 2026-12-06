clc; clear;

tic;
%% Directional detection and communication probability versus IU density
alpha = 3;
% Include lambda = 0.02 explicitly for comparison with pc.m.
lambda_ppp = sort([0.0005,0.005,0.01:0.01:0.14]);
theta_set = [pi/6,pi/3,2*pi/3];
theta_labels = {'\pi/6','\pi/3','2\pi/3'};

%% Shared parameters
R = 200;
r = 0.01:0.01:R;

%% Directional detection probability for alpha = 3
lambda_w = 0.125;
Ps = 0.1;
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
sigma = (2^(2*T*beta/eta)-1)/(2*T*Bs);
ksi = sigma*(4*pi)^3/(Ps*lambda_w^2);
pd_integral = sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha) ...
    ./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*0.01);

%% Directional communication probability for alpha = 3
N0_comm = Ts*K*1e6*L;   % N_C = k*T_s*B_C*L, B_C = 1 MHz
P_c = 0.1;
d_0 = 10;
phi0 = 1;
pc_integral = sum(phi0*d_0^alpha.*r.^(1-alpha) ...
    ./(1+phi0*d_0^alpha.*r.^(-alpha))*0.01);

Pd_a3 = zeros(length(theta_set),length(lambda_ppp));
Pc_a3 = zeros(length(theta_set),length(lambda_ppp));
for beam = 1:length(theta_set)
    theta = theta_set(beam);
    Gt = 2/(1-cos(theta/2));
    pd_noise = exp(-ksi*D_detect^(2*alpha)*N0_detect/Gt^2/mu_mean);
    pc_noise = exp(-phi0/P_c/Gt^2*d_0^alpha*N0_comm);
    directional_density = lambda_ppp*theta^2/(2*pi);
    Pd_a3(beam,:) = pd_noise*exp(-directional_density*pd_integral);
    Pc_a3(beam,:) = pc_noise*exp(-directional_density*pc_integral);
end

%% Directional Monte Carlo simulations
topology_pd = 5000;
topology_pc = 5000;
sim_Pd_a3 = simulate_directional_detection(lambda_ppp,theta_set,alpha,R, ...
    lambda_w,Ps,sigma,N0_detect,mu_mean,D_detect,topology_pd);
sim_Pc_a3 = simulate_directional_communication(lambda_ppp,theta_set,alpha,R, ...
    P_c,N0_comm,d_0,topology_pc);

%% Comparison plot
fig_pc_pd_lambda = figure('Color','w','Position',[100,100,900,600]);
ax = axes('Parent',fig_pc_pd_lambda);
hold(ax,'on'); box(ax,'on'); grid(ax,'on');

theta_colors = [0,0,1; 1,0,0; 0.50,0,0.75];
theta_markers = {'o','s','^'};
h_legend = gobjects(1,2*length(theta_set));
for beam = 1:length(theta_set)
    color = theta_colors(beam,:);
    marker = theta_markers{beam};

    % MATLAB fills a multi-column legend column by column: this order keeps
    % P_D on the left and P_C on the right for each matching beamwidth.
    h_legend(beam) = plot(ax,nan,nan,['-',marker], ...
        'Color',color,'MarkerEdgeColor',color,'MarkerFaceColor',color, ...
        'LineWidth',1.4,'MarkerSize',6, ...
        'DisplayName',sprintf('P_{D}, \\theta_d = %s',theta_labels{beam}));
    plot(ax,lambda_ppp,Pd_a3(beam,:),'-', ...
        'Color',color,'LineWidth',1.4,'HandleVisibility','off');
    plot(ax,lambda_ppp,sim_Pd_a3(beam,:),marker, ...
        'Color',color,'MarkerEdgeColor',color,'MarkerFaceColor',color, ...
        'LineWidth',1.0,'MarkerSize',6,'HandleVisibility','off');

    h_legend(beam+length(theta_set)) = plot(ax,nan,nan,['--',marker], ...
        'Color',color,'MarkerEdgeColor',color,'MarkerFaceColor','w', ...
        'LineWidth',1.4,'MarkerSize',6, ...
        'DisplayName',sprintf('P_{C}, \\theta_d = %s',theta_labels{beam}));
    plot(ax,lambda_ppp,Pc_a3(beam,:),'--', ...
        'Color',color,'LineWidth',1.4,'HandleVisibility','off');
    plot(ax,lambda_ppp,sim_Pc_a3(beam,:),marker, ...
        'Color',color,'MarkerEdgeColor',color,'MarkerFaceColor','w', ...
        'LineWidth',1.0,'MarkerSize',6,'HandleVisibility','off');
end

xlabel(ax,'Density of IUs');
ylabel(ax,'Probability');
set(ax,'XScale','linear');
xlim(ax,[0,0.14]); ylim(ax,[0,1]);
xticks(ax,0:0.02:0.14);
%xticklabels(ax,{'0','0.02','0.04','0.06','0.08','0.10'});
yticks(ax,0:0.1:1);
set(ax,'FontName','Times New Roman','FontSize',15,'TickLabelInterpreter','tex');
legend(ax,h_legend,'Location','northeast','NumColumns',2, ...
    'FontName','Times New Roman','FontSize',11,'Interpreter','tex');

%% Local simulation functions
function sim_pd = simulate_directional_detection(lambda_ppp,theta_set,alpha,R, ...
        lambda_w,Ps,sigma,N0,mu_mean,D_detect,topology)
l_p = 300;
expected_nodes = (2*l_p)^2*lambda_ppp;
sim_pd = zeros(length(theta_set),length(lambda_ppp));
for beam = 1:length(theta_set)
    G_t = 2/(1-cos(theta_set(beam)/2));
    for lam = 1:length(lambda_ppp)
        n_c = poissrnd(expected_nodes(lam),1,topology);
        mu = exprnd(mu_mean,1,topology);
        r_threshold = zeros(1,topology);
        parfor top = 1:topology
            [distances,gains] = directional_interferers(n_c(top),l_p,R,G_t);
            fading = exprnd(1,1,length(distances));
            interference = sum(Ps*lambda_w^2/(4*pi)^2*distances.^(-alpha) ...
                .*fading.*gains);
            r_threshold(top) = (Ps*lambda_w^2*mu(top)*G_t^2 ...
                /(4*pi)^3/sigma/(interference+N0))^(1/(2*alpha));
        end
        sim_pd(beam,lam) = mean(D_detect <= r_threshold);
    end
end
end

function sim_pc = simulate_directional_communication(lambda_ppp,theta_set,alpha,R, ...
        P_c,N0,d_0,topology)
l_p = 300;
expected_nodes = (2*l_p)^2*lambda_ppp;
gamma_c = 1;
sim_pc = zeros(length(theta_set),length(lambda_ppp));
for beam = 1:length(theta_set)
    G_t = 2/(1-cos(theta_set(beam)/2));
    for lam = 1:length(lambda_ppp)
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
        sim_pc(beam,lam) = mean(d_0 <= r_threshold);
    end
end
end

function [distances,gains] = directional_interferers(node_count,l_p,R,G_t)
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
transmitter_gain = G_t*(abs(wrap_to_pi( ...
    transmitter_direction-transmitter_boresight)) <= beamwidth/2);
gains = receiver_gain.*transmitter_gain;
end

function wrapped = wrap_to_pi(angle)
wrapped = mod(angle+pi,2*pi)-pi;
end

toc;
