clc; clear all;

%% ====================== Parameter setting ======================
% Network / channel parameters (consistent with pd.m and Pc.m)
lambda_ppp = [0.005, 0.01, 0.02];   % IU density (nodes per m^2)
alpha_values = [3, 5];               % path-loss exponent
R = 200;                             % network radius (m)

% Detection (sensing) parameters
lambda_w = 0.125;       % wavelength (m): 0.125 m = 2.4 GHz (IoT ISM band); 0.0833 m = 3.6 GHz
Ps = 0.1;                 % detection transmit power (W)
T = 1e-6;               % radar pulse duration (s)
eta = 0.01;             % duty cycle
D_detect = 10;          % detection distance (m)
Ts = 290;               % standard temperature (K)
K = 1.38e-23;           % Boltzmann constant
L = 10^(10/10);         % system loss factor (10 dB)
mu_mean = 10;           % average target RCS (10 dBsm -> 10 m^2)
beta = 1e3;             % detection rate threshold (bit/s)

% Communication parameters (N_C = K*Ts*B_C*L is computed inside calc_communication_probability)
P_c = 0.1;                % communication transmit power (W)
d_0 = 10;               % communication distance (m)
gamma = 1e6;            % communication rate threshold (bit/s)

% Total bandwidth and sweep range
B_total = 11e6;                       % total bandwidth (Hz)
B_D_vec = 0.5e6 : 0.1e6 : 10.9e6;     % detection bandwidth sweep (Hz)
B_C_vec = B_total - B_D_vec;          % communication bandwidth (Hz)
B_D_MHz = B_D_vec / 1e6;

% Numerical integration of the interference integrals
dr = 0.01;
r = 0.01 : dr : R;

%% ====================== Figure 1: P_D, P_C vs B_D ======================
theta_d_fixed = pi/3;
G_fixed = 2/(1 - cos(theta_d_fixed/2));

colors = {[0.85,0.33,0.10],[0,0.45,0.74],[0.47,0.67,0.19]};
line_alpha = {'-','--'};

Pd_store = zeros(length(alpha_values), length(lambda_ppp), length(B_D_vec));
Pc_store = zeros(length(alpha_values), length(lambda_ppp), length(B_D_vec));

for a = 1:length(alpha_values)
    alpha = alpha_values(a);
    for lam = 1:length(lambda_ppp)
        lambda = lambda_ppp(lam);
        for k = 1:length(B_D_vec)
            Pd = calc_detection_probability(B_D_vec(k), alpha, lambda, G_fixed, ...
                lambda_w, Ps, T, eta, D_detect, K, Ts, L, mu_mean, beta, ...
                theta_d_fixed, r, dr);
            Pc = calc_communication_probability(B_C_vec(k), alpha, lambda, G_fixed, ...
                K, Ts, L, P_c, d_0, gamma, theta_d_fixed, r, dr);
            Pd_store(a,lam,k) = Pd;
            Pc_store(a,lam,k) = Pc;
        end
    end
end

% Figure 1: P_D and P_C vs B_D, one figure per alpha value.
% P_D = red solid, P_C = blue dashed; marker distinguishes lambda.
red  = [1, 0, 0];
blue = [0, 0, 1];
lambda_markers = {'o', 's', '^'};      % one marker per lambda value
marker_idx = 1:10:length(B_D_MHz);     % sparse markers

for a = 1:length(alpha_values)
    figure('Color','w','Position',[100,100,760,460]);
    hold on; box on; grid on;
    for lam = 1:length(lambda_ppp)
        mk = lambda_markers{lam};
        plot(B_D_MHz, squeeze(Pd_store(a,lam,:)), ['-' mk], 'Color', red, ...
            'LineWidth', 1.4, 'MarkerSize', 5, 'MarkerFaceColor', red, ...
            'MarkerIndices', marker_idx, 'HandleVisibility','off');
        plot(B_D_MHz, squeeze(Pc_store(a,lam,:)), ['--' mk], 'Color', blue, ...
            'LineWidth', 1.4, 'MarkerSize', 5, 'MarkerFaceColor','none', ...
            'MarkerIndices', marker_idx, 'HandleVisibility','off');
    end
    xlabel('Detection bandwidth $B_{\mathrm{D}}$ (MHz)', 'Interpreter','latex');
    ylabel('Probability');
    title(sprintf('Bandwidth trade-off ($\\alpha = %g$, $\\theta_d = \\pi/3$, $B_{\\rm total} = %d$ MHz)', ...
        alpha_values(a), B_total/1e6), 'Interpreter','latex');
    xlim([B_D_MHz(1), B_total/1e6]); ylim([0, 1]);
    set(gca, 'FontName','Times New Roman', 'FontSize', 12, 'TickLabelInterpreter','latex');

    % Legend: 6 entries, two columns (left = P_D, right = P_C).
    h = zeros(1,6); labels = cell(1,6);
    for lam = 1:length(lambda_ppp)
        mk = lambda_markers{lam};
        h(lam) = plot(nan, nan, ['-' mk], 'Color', red, 'LineWidth', 1.4, ...
            'MarkerSize', 5, 'MarkerFaceColor', red);
        labels{lam} = sprintf('$P_{\\mathrm{D}},\\ \\lambda=%.3g$', lambda_ppp(lam));
    end
    for lam = 1:length(lambda_ppp)
        mk = lambda_markers{lam};
        h(3+lam) = plot(nan, nan, ['--' mk], 'Color', blue, 'LineWidth', 1.4, ...
            'MarkerSize', 5, 'MarkerFaceColor','none');
        labels{3+lam} = sprintf('$P_{\\mathrm{C}},\\ \\lambda=%.3g$', lambda_ppp(lam));
    end
    legend(h, labels, 'Interpreter','latex','Location','northeast','NumColumns',2);
end

%% ====================== Figure 2: optimal B_D vs theta_d ======================
theta_d_vec = pi/6 : 0.05 : 2*pi/3;   % beamwidth sweep (rad)
opt_Bd = zeros(length(alpha_values), length(lambda_ppp), length(theta_d_vec));

for a = 1:length(alpha_values)
    alpha = alpha_values(a);
    for lam = 1:length(lambda_ppp)
        lambda = lambda_ppp(lam);
        for t = 1:length(theta_d_vec)
            theta_d = theta_d_vec(t);
            G = 2/(1 - cos(theta_d/2));
            min_vec = zeros(1, length(B_D_vec));
            for k = 1:length(B_D_vec)
                Pd = calc_detection_probability(B_D_vec(k), alpha, lambda, G, ...
                    lambda_w, Ps, T, eta, D_detect, K, Ts, L, mu_mean, beta, ...
                    theta_d, r, dr);
                Pc = calc_communication_probability(B_C_vec(k), alpha, lambda, G, ...
                    K, Ts, L, P_c, d_0, gamma, theta_d, r, dr);
                min_vec(k) = min(Pd, Pc);
            end
            [~, idx] = max(min_vec);
            opt_Bd(a,lam,t) = B_D_MHz(idx);
        end
    end
end

fig2 = figure('Color','w','Position',[100,100,900,460]);
hold on; box on; grid on;
marker_idx2 = 1:5:length(theta_d_vec);   % sparse markers, every 5th sample
for a = 1:length(alpha_values)
    ls = line_alpha{a};
    for lam = 1:length(lambda_ppp)
        c = colors{lam};
        plot(theta_d_vec, squeeze(opt_Bd(a,lam,:)), [ls 'o'], 'Color', c, ...
            'LineWidth', 1.4, 'MarkerSize', 5, 'MarkerFaceColor', c, ...
            'MarkerIndices', marker_idx2, 'HandleVisibility','off');
    end
end

xlabel('Beamwidth $\theta_{\mathrm{d}}$ (rad)', 'Interpreter','latex');
ylabel('Optimal detection bandwidth $B_{\mathrm{D}}^*$ (MHz)', 'Interpreter','latex');
title(sprintf('Optimal bandwidth allocation vs. beamwidth ($B_{\\rm total} = %d$ MHz)', ...
    B_total/1e6), 'Interpreter','latex');
set(gca, 'FontName','Times New Roman', 'FontSize', 12, 'TickLabelInterpreter','latex');
xticks([pi/6, pi/4, pi/3, pi/2, 2*pi/3]);
xticklabels({'\pi/6','\pi/4','\pi/3','\pi/2','2\pi/3'});

% Legend: line style = alpha, color = lambda
h = zeros(1,5);
h(1) = plot(nan, nan, '-', 'Color', [0.35,0.35,0.35], 'LineWidth', 1.4);
h(2) = plot(nan, nan, '--', 'Color', [0.35,0.35,0.35], 'LineWidth', 1.4);
h(3) = plot(nan, nan, '-', 'Color', colors{1}, 'LineWidth', 1.4);
h(4) = plot(nan, nan, '-', 'Color', colors{2}, 'LineWidth', 1.4);
h(5) = plot(nan, nan, '-', 'Color', colors{3}, 'LineWidth', 1.4);
legend(h, {'$\alpha = 3$', '$\alpha = 5$', ...
    '$\lambda = 0.005$', '$\lambda = 0.010$', '$\lambda = 0.020$'}, ...
    'Interpreter','latex','Location','northeast','NumColumns',2);

%% ====================== Local functions ======================
function Pd = calc_detection_probability(B_D, alpha, lambda, G, ...
    lambda_w, Ps, T, eta, D_detect, K, Ts, L, mu_mean, beta, theta_d, r, dr)
    xi = (2^(2*T*beta/eta) - 1) / (2*T*B_D);
    zeta = xi * (4*pi)^3 / (Ps * lambda_w^2);
    N_D = K * Ts * B_D * L;
    A1 = exp(-zeta * D_detect^(2*alpha) * N_D / (mu_mean * G^2));
    integrand = 4*pi*xi*D_detect^(2*alpha) .* r.^(1-alpha) ./ ...
        (mu_mean + 4*pi*xi*D_detect^(2*alpha) .* r.^(-alpha));
    intg = sum(integrand) * dr;
    A2 = exp(-lambda * theta_d^2/(2*pi) * intg);
    Pd = A1 * A2;
end

function Pc = calc_communication_probability(B_C, alpha, lambda, G, ...
    K, Ts, L, P_c, d_0, gamma, theta_d, r, dr)
    phi0 = 2^(gamma/B_C) - 1;
    N_C = K * Ts * B_C * L;
    A1 = exp(-phi0 * d_0^alpha * N_C / (P_c * G^2));
    integrand = phi0 * d_0^alpha .* r.^(1-alpha) ./ ...
        (1 + phi0 * d_0^alpha .* r.^(-alpha));
    intg = sum(integrand) * dr;
    A2 = exp(-lambda * theta_d^2/(2*pi) * intg);
    Pc = A1 * A2;
end
