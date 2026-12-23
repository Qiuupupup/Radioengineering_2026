clc; clear;

%% Maximum directional beamwidth satisfying both probability targets
alpha_values = [3,5];
target_PC = 0.8;
target_PD = 0.8;
lambda_ppp = 0:0.0005:0.01;
theta_limits = [0,pi]; % Cap at pi: widest directional beam with G = 2 (3 dB gain).

validateattributes(target_PC,{'numeric'},{'scalar','real','>',0,'<=',1});
validateattributes(target_PD,{'numeric'},{'scalar','real','>',0,'<=',1});
validateattributes(theta_limits,{'numeric'},{'vector','numel',2,'real','finite','nonnegative','increasing','<=',pi});

%% Same directional analytical model as Pc_Pd_lambda.m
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

validateattributes(lambda_ppp,{'numeric'},{'vector','real','finite','nonnegative','increasing'});

%% Solve the individual bounds, then intersect the feasible intervals
lambda_curve = linspace(lambda_ppp(1),lambda_ppp(end),1001);
theta_upper_PD = nan(numel(alpha_values),numel(lambda_ppp));
theta_upper_PC = nan(size(theta_upper_PD));
theta_upper_joint = nan(size(theta_upper_PD));
theta_curve_joint = nan(numel(alpha_values),numel(lambda_curve));
PD_at_bound = nan(size(theta_upper_PD));
PC_at_bound = nan(size(theta_upper_PD));
inverse_gain_squared = @(theta) ((1-cos(theta/2))/2).^2;
for a = 1:numel(alpha_values)
    alpha = alpha_values(a);
    pd_integral = sum(4*pi*sigma*D_detect^(2*alpha).*r.^(1-alpha) ...
        ./(mu_mean+4*pi*sigma*D_detect^(2*alpha).*r.^(-alpha))*0.01);
    pc_integral = sum(phi0*d_0^alpha.*r.^(1-alpha) ...
        ./(1+phi0*d_0^alpha.*r.^(-alpha))*0.01);
    % P = exp(-cost); both costs increase monotonically with theta.
    % pd_cost = noise cost (1st term) + interference cost (2nd term).
    % The noise term MUST be kept: for alpha=5 it caps the max beamwidth below pi at low density (P_D(theta=pi,lambda=0)=0.389<0.8).
    pd_cost = @(theta,lambda) ksi*D_detect^(2*alpha)*N0_detect/mu_mean ...
        .*inverse_gain_squared(theta)+lambda.*theta.^2/(2*pi)*pd_integral;
    pc_cost = @(theta,lambda) phi0/P_c*d_0^alpha*N0_comm ...
        .*inverse_gain_squared(theta)+lambda.*theta.^2/(2*pi)*pc_integral;
    for lam = 1:numel(lambda_ppp)
        density = lambda_ppp(lam);
        theta_upper_PD(a,lam) = maximum_beamwidth( ...
            @(theta) pd_cost(theta,density),-log(target_PD),theta_limits);
        theta_upper_PC(a,lam) = maximum_beamwidth( ...
            @(theta) pc_cost(theta,density),-log(target_PC),theta_limits);
    end
    valid = isfinite(theta_upper_PD(a,:)) & isfinite(theta_upper_PC(a,:));
    theta_upper_joint(a,valid) = min(theta_upper_PD(a,valid),theta_upper_PC(a,valid));
    PD_at_bound(a,:) = exp(-pd_cost(theta_upper_joint(a,:),lambda_ppp));
    PC_at_bound(a,:) = exp(-pc_cost(theta_upper_joint(a,:),lambda_ppp));

    theta_curve_PD = arrayfun(@(density) maximum_beamwidth( ...
        @(theta) pd_cost(theta,density),-log(target_PD),theta_limits),lambda_curve);
    theta_curve_PC = arrayfun(@(density) maximum_beamwidth( ...
        @(theta) pc_cost(theta,density),-log(target_PC),theta_limits),lambda_curve);
    curve_valid = isfinite(theta_curve_PD) & isfinite(theta_curve_PC);
    theta_curve_joint(a,curve_valid) = min( ...
        theta_curve_PD(curve_valid),theta_curve_PC(curve_valid));
    if any(~valid)
        fprintf('Alpha = %g: %d of %d density samples are infeasible.\n', ...
            alpha,nnz(~valid),numel(lambda_ppp));
    end
end

feasible = isfinite(theta_upper_joint);
% NaN denotes no feasible beamwidth within theta_limits, not a zero bound.
beamwidth_results = table( ...
    reshape(repmat(alpha_values(:),1,numel(lambda_ppp)),[],1), ...
    reshape(repmat(lambda_ppp,numel(alpha_values),1),[],1), ...
    theta_upper_PD(:),theta_upper_PC(:), ...
    theta_upper_joint(:),theta_upper_joint(:)*180/pi, ...
    PD_at_bound(:),PC_at_bound(:),feasible(:), ...
    'VariableNames',{'Alpha','Density','ThetaUpper_PD','ThetaUpper_PC', ...
    'ThetaUpper_Both','ThetaUpper_Both_Deg','PD_at_bound','PC_at_bound','Feasible'});

%% Plot the simultaneous upper bound, following the reference figure
fig_beamwidth_lambda = figure('Color','w','Position',[100,100,760,560]);
ax = axes('Parent',fig_beamwidth_lambda);
hold(ax,'on'); box(ax,'on'); grid(ax,'on');
alpha_colors = [1,0,0; 0,0,1];
alpha_lines = {'-','--'};
alpha_markers = {'o','s'};
h_legend = gobjects(1,numel(alpha_values));
for a = 1:numel(alpha_values)
    color = alpha_colors(a,:);
    plot(ax,lambda_curve,theta_curve_joint(a,:),alpha_lines{a},'Color',color, ...
        'LineWidth',1.5,'HandleVisibility','off');
    % Markers show analytical upper bounds, not simulation results.
    plot(ax,lambda_ppp,theta_upper_joint(a,:),alpha_markers{a}, ...
        'Color',color,'MarkerFaceColor','none','MarkerSize',6, ...
        'LineWidth',1.2,'HandleVisibility','off');
    h_legend(a) = plot(ax,nan,nan,[alpha_lines{a},alpha_markers{a}],'Color',color, ...
        'MarkerFaceColor','none','MarkerSize',6,'LineWidth',1.5, ...
        'DisplayName',sprintf('\\alpha = %g',alpha_values(a)));
end
xlabel(ax,'Density of IUs, \lambda','Interpreter','tex');
ylabel(ax,'Maximum beamwidth of directional antennas');
title(ax,sprintf('P_{D} \\geq %.2g, P_{C} \\geq %.2g', ...
    target_PD,target_PC),'Interpreter','tex','FontWeight','normal');
legend(ax,h_legend,'Location','northeast','Interpreter','tex');
set(ax,'XScale','linear','FontName','Times New Roman','FontSize',15, ...
    'TickLabelInterpreter','tex');
xlim(ax,[min(lambda_ppp),max(lambda_ppp)]);
lambda_ticks = 0:0.001:0.01;
xticks(ax,lambda_ticks);
xticklabels(ax,arrayfun(@(density) sprintf('%.3g',density),lambda_ticks, ...
    'UniformOutput',false));
ylim(ax,theta_limits);
yticks(ax,(0:4)*pi/4);
yticklabels(ax,{'0','\pi/4','\pi/2','3\pi/4','\pi'});
if ~any(feasible)
    text(ax,0.5,0.5,'No feasible beamwidth in the specified range', ...
        'Units','normalized','HorizontalAlignment','center','FontSize',12);
end

%% Local function: monotone constraint with an explicit feasibility check
function theta_upper = maximum_beamwidth(cost,budget,theta_limits)
theta_low = theta_limits(1);
theta_high = theta_limits(2);
if cost(theta_low) > budget
    theta_upper = nan;
elseif cost(theta_high) <= budget
    theta_upper = theta_high;
else
    % Return the feasible side of the root bracket to respect the target.
    for iteration = 1:60
        theta_mid = (theta_low+theta_high)/2;
        if cost(theta_mid) <= budget
            theta_low = theta_mid;
        else
            theta_high = theta_mid;
        end
    end
    theta_upper = theta_low;
end
end
