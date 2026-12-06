clc; clear;

%% Maximum IU density under directional detection and communication targets
alpha_values = [3,5];
target_PC = 0.8;
target_PD = 0.8;
theta_d = linspace(pi/6,2*pi/3,201);

validateattributes(target_PC,{'numeric'},{'scalar','real','>',0,'<=',1});
validateattributes(target_PD,{'numeric'},{'scalar','real','>',0,'<=',1});
% The density bound is unbounded as theta approaches zero in this model.
validateattributes(theta_d,{'numeric'}, ...
    {'vector','real','finite','positive','increasing','<=',2*pi});

%% Directional analytical parameters from beamwidth_lambda.m
R = 200;
r = 0.01:0.01:R;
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

N0_comm = Ts*K*1e6*L;   % N_C = k*T_s*B_C*L, B_C = 1 MHz
P_c = 0.1;
d_0 = 10;
phi0 = 1;

%% Invert P = exp(-noise_cost - lambda*density_coefficient)
inverse_gain_squared = ((1-cos(theta_d/2))/2).^2;
lambda_upper_PD = nan(numel(alpha_values),numel(theta_d));
lambda_upper_PC = nan(size(lambda_upper_PD));
lambda_upper_joint = nan(size(lambda_upper_PD));
PD_at_bound = nan(size(lambda_upper_PD));
PC_at_bound = nan(size(lambda_upper_PD));
for a = 1:numel(alpha_values)
    alpha = alpha_values(a);
    pd_integral = sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha) ...
        ./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*0.01);
    pc_integral = sum(phi0*d_0^alpha.*r.^(1-alpha) ...
        ./(1+phi0*d_0^alpha.*r.^(-alpha))*0.01);
    pd_noise_cost = ksi*D_detect^(2*alpha)*N0_detect/mu_mean ...
        .*inverse_gain_squared;
    pc_noise_cost = phi0/P_c*d_0^alpha*N0_comm ...
        .*inverse_gain_squared;
    pd_density_coefficient = theta_d.^2/(2*pi)*pd_integral;
    pc_density_coefficient = theta_d.^2/(2*pi)*pc_integral;

    lambda_upper_PD(a,:) = (-log(target_PD)-pd_noise_cost)./pd_density_coefficient;
    lambda_upper_PC(a,:) = (-log(target_PC)-pc_noise_cost)./pc_density_coefficient;
    lambda_upper_PD(a,lambda_upper_PD(a,:) < 0) = nan;
    lambda_upper_PC(a,lambda_upper_PC(a,:) < 0) = nan;
    valid = isfinite(lambda_upper_PD(a,:)) & isfinite(lambda_upper_PC(a,:));
    lambda_upper_joint(a,valid) = min( ...
        lambda_upper_PD(a,valid),lambda_upper_PC(a,valid));
    PD_at_bound(a,:) = exp(-pd_noise_cost ...
        -lambda_upper_joint(a,:).*pd_density_coefficient);
    PC_at_bound(a,:) = exp(-pc_noise_cost ...
        -lambda_upper_joint(a,:).*pc_density_coefficient);
end
feasible = isfinite(lambda_upper_joint);

% NaN means no nonnegative density satisfies both targets at that beamwidth.
density_results = table( ...
    reshape(repmat(alpha_values(:),1,numel(theta_d)),[],1), ...
    reshape(repmat(theta_d,numel(alpha_values),1),[],1), ...
    reshape(repmat(theta_d*180/pi,numel(alpha_values),1),[],1), ...
    lambda_upper_PD(:),lambda_upper_PC(:),lambda_upper_joint(:), ...
    PD_at_bound(:),PC_at_bound(:),feasible(:), ...
    'VariableNames',{'Alpha','Beamwidth','Beamwidth_Deg','DensityUpper_PD', ...
    'DensityUpper_PC','DensityUpper_Both','PD_at_bound','PC_at_bound','Feasible'});
for a = 1:numel(alpha_values)
    fprintf('Alpha = %g: joint constraint feasible at %d of %d beamwidth samples.\n', ...
        alpha_values(a),nnz(feasible(a,:)),numel(theta_d));
end

%% Plot the joint maximum IU density against beamwidth
fig_lambda_beamwidth = figure('Color','w','Position',[100,100,760,560]);
ax = axes('Parent',fig_lambda_beamwidth);
hold(ax,'on'); box(ax,'on'); grid(ax,'on');
alpha_colors = [1,0,0; 0,0,1];
alpha_lines = {'-','--'};
alpha_markers = {'o','s'};
h_legend = gobjects(1,numel(alpha_values));
marker_indices = unique(round(linspace(1,numel(theta_d),13)));
for a = 1:numel(alpha_values)
    color = alpha_colors(a,:);
    plot(ax,theta_d,lambda_upper_joint(a,:),alpha_lines{a},'Color',color, ...
        'LineWidth',1.5,'HandleVisibility','off');
    plot(ax,theta_d(marker_indices),lambda_upper_joint(a,marker_indices),alpha_markers{a}, ...
        'Color',color,'MarkerFaceColor',color,'MarkerSize',5, ...
        'LineWidth',1.1,'HandleVisibility','off');
    h_legend(a) = plot(ax,nan,nan,[alpha_lines{a},alpha_markers{a}],'Color',color, ...
        'MarkerFaceColor',color,'MarkerSize',5,'LineWidth',1.5, ...
        'DisplayName',sprintf('\\alpha = %g',alpha_values(a)));
end
xlabel(ax,'Beamwidth of directional antennas');
ylabel(ax,'Maximum density of IUs');
title(ax,sprintf('P_{D} \\geq %.2g, P_{C} \\geq %.2g', ...
    target_PD,target_PC),'Interpreter','tex','FontWeight','normal');
legend(ax,h_legend,'Location','northeast','Interpreter','tex');
xlim(ax,[theta_d(1),theta_d(end)]);
xticks(ax,[pi/6,pi/4,pi/3,5*pi/12,pi/2,7*pi/12,2*pi/3]);
xticklabels(ax,{'\pi/6','\pi/4','\pi/3','5\pi/12', ...
    '\pi/2','7\pi/12','2\pi/3'});
ylim(ax,[0,0.012]);
yticks(ax,0:0.002:0.012);
if ~any(feasible)
    text(ax,0.5,0.5,'No feasible nonnegative IU density', ...
        'Units','normalized','HorizontalAlignment','center','FontSize',12);
end
set(ax,'FontName','Times New Roman','FontSize',15,'TickLabelInterpreter','tex');
