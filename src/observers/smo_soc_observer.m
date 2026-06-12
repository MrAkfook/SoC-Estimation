function smo_soc_observer()
%% smo_soc_observer.m
% Sliding-mode observer (SMO) for state-of-charge of the 2nd-order Thevenin
% ECM identified in extract_thevenin_params.m. Demonstrated on the FUDS
% profile (25 C) with a deliberately WRONG initial SoC to show that the
% observer rejects the initial-condition error and converges to the true SoC.
%
% PLANT / OBSERVER (states x = [SoC, V1, V2]):
%   SoC(k+1) = SoC(k) - eta*I(k)*dt/(3600*Q)
%   Vi(k+1)  = ai*Vi(k) + Ri*(1-ai)*I(k),     ai = exp(-dt/taui)
%   y = Vt   = OCV(SoC) - R0*I - V1 - V2          (I > 0 = discharge)
%
% SLIDING-MODE CORRECTION
%   sliding surface  s = V_meas - Vt_hat   (terminal-voltage error)
%   SoC_hat(k+1) += L_soc * sat(s/eps) * dt
% The RC error dynamics are autonomously exponentially stable (poles -1/tau_i,
% driven by the measured current), so they need no injection; only SoC -- a
% pure integrator with no self-decay -- is corrected. OCV(SoC) is monotonic,
% so sign(s) gives the correct SoC update direction. sat() with a boundary
% layer eps replaces sign() to suppress chattering.

clear; clc;
src  = fileparts(fileparts(mfilename('fullpath')));   % .../src
root = fileparts(src); addpath(genpath(src));
data = fullfile(root, 'data');
pDir = fullfile(root, 'results', 'params');
fDir = fullfile(root, 'results', 'figures');
rDir = fullfile(root, 'results', 'runs');
if ~isfolder(rDir), mkdir(rDir); end

%% ---- load identified ECM parameters + OCV table --------------------
P = load(fullfile(pDir, 'thevenin_params_25C.mat'));
R0=P.R0; R1=P.R1; tau1=P.tau1; R2=P.R2; tau2=P.tau2; Q_Ah=P.Q_Ah;
S = load(fullfile(pDir, 'ocv_soc_25C.mat'));
ocvFcn = @(soc) interp1(S.soc_grid, S.ocv_grid, min(max(soc,0),1), 'pchip');
eta = 1.0;

%% ---- load FUDS profile (validation data) ---------------------------
prof = calce_load_dynamic(fullfile(data, '11_06_2015_SP20-2_FUDS_80SOC.xls'));
t = prof.t; I = prof.I; V = prof.V; dt = prof.dt; N = numel(t);

SoC0_true = 0.80;                                   % true start SoC
SoC_ref = SoC0_true - eta*cumsum(I.*dt)/(3600*Q_Ah); % Coulomb-counted truth

%% ---- SMO settings --------------------------------------------------
SoC_hat0 = 0.50;          % WRONG initial guess (true is 0.80 -> 30% error)
epsBL    = 0.005;         % boundary layer (V) -- chattering suppression
L_soc    = 5e-3;          % sliding gain (SoC per second when saturated)

%% ---- run observer + an open-loop counter from the same wrong init --
SoC_hat = zeros(N,1); Vt_hat = zeros(N,1); s_hist = zeros(N,1);
SoC_ol  = zeros(N,1);                       % open-loop CC from wrong init
xs = SoC_hat0; v1 = 0; v2 = 0; xol = SoC_hat0;
for k = 1:N
    yk = ocvFcn(xs) - R0*I(k) - v1 - v2;    % observer output
    s  = V(k) - yk;                          % sliding surface
    c  = max(min(s/epsBL, 1), -1);           % sat(s/eps)

    SoC_hat(k) = xs; Vt_hat(k) = yk; s_hist(k) = s; SoC_ol(k) = xol;

    % state propagation (+ sliding injection on SoC only)
    xs = xs - eta*I(k)*dt(k)/(3600*Q_Ah) + L_soc*c*dt(k);
    xs = max(min(xs,1),0);
    a1 = exp(-dt(k)/tau1); a2 = exp(-dt(k)/tau2);
    v1 = a1*v1 + R1*(1-a1)*I(k);
    v2 = a2*v2 + R2*(1-a2)*I(k);
    xol = max(min(xol - eta*I(k)*dt(k)/(3600*Q_Ah), 1), 0);
end

%% ---- metrics -------------------------------------------------------
socErr = SoC_hat - SoC_ref;
% settling time: first time the error enters the +/-2% band (IC rejection)
tol = 0.02; ci = find(abs(socErr) < tol, 1);
if isempty(ci), tConv = NaN; else, tConv = t(ci); end
% post-convergence stats over the ECM-valid window (settled, SoC>=5%, knee out)
postk   = (t >= tConv) & (SoC_ref >= 0.05);
rmse_post = sqrt(mean(socErr(postk).^2));
maxe_post = max(abs(socErr(postk)));
vt_rmse   = sqrt(mean((Vt_hat(postk) - V(postk)).^2));

fprintf('--- SMO SoC observer on FUDS (25 C) ---\n');
fprintf('  True SoC0 = %.2f,  observer init = %.2f  (initial error %.0f%%)\n', ...
        SoC0_true, SoC_hat0, abs(SoC0_true-SoC_hat0)*100);
fprintf('  Gains: L_soc = %.1e /s,  boundary layer eps = %.0f mV\n', L_soc, epsBL*1e3);
fprintf('  Settling to <%.0f%% SoC error at t = %.0f s (from %.0f%% initial error)\n', ...
        tol*100, tConv, abs(SoC0_true-SoC_hat0)*100);
fprintf('  Post-convergence SoC error (settled, SoC>=5%%): RMSE = %.3f%%,  max = %.3f%%\n', ...
        rmse_post*100, maxe_post*100);
fprintf('  Final SoC: observer = %.3f, reference = %.3f, open-loop(wrong) = %.3f\n', ...
        SoC_hat(end), SoC_ref(end), SoC_ol(end));
fprintf('  Terminal-voltage RMSE (post-convergence) = %.2f mV\n', vt_rmse*1e3);

%% ---- save + plot ---------------------------------------------------
save(fullfile(rDir,'smo_result_25C.mat'), 't','SoC_hat','SoC_ref','SoC_ol', ...
     'socErr','Vt_hat','V','s_hist','SoC_hat0','L_soc','epsBL','tConv','rmse_post','maxe_post');

figure('Name','SMO SoC observer (FUDS, 25 C)','Position',[100 100 950 760]);
subplot(3,1,1);
  plot(t, SoC_ref*100,'k','LineWidth',1.4); hold on;
  plot(t, SoC_ol*100,'b:','LineWidth',1.1);
  plot(t, SoC_hat*100,'r--','LineWidth',1.3); grid on; hold off;
  ylabel('SoC (%)'); legend('reference (Coulomb)','open-loop (wrong init)', ...
         'SMO estimate','Location','northeast');
  title(sprintf('SMO SoC estimation -- init %.0f%% vs true %.0f%%, settles in %.0f s', ...
        SoC_hat0*100, SoC0_true*100, tConv));
subplot(3,1,2);
  plot(t, socErr*100,'r'); grid on; hold on;
  yline(tol*100,'k:'); yline(-tol*100,'k:'); hold off;
  ylabel('SoC error (%)'); ylim([-35 10]);
  title(sprintf('SoC estimation error -- post-convergence RMSE %.2f%%', rmse_post*100));
subplot(3,1,3);
  plot(t, V,'k', t, Vt_hat,'r--'); grid on;
  ylabel('V_t (V)'); xlabel('time (s)');
  legend('measured','observer','Location','best');
  title(sprintf('Terminal voltage -- RMSE %.2f mV', vt_rmse*1e3));
saveas(gcf, fullfile(fDir,'smo_soc_25C.png'));
fprintf('\nSaved smo_result_25C.mat and smo_soc_25C.png\n');
end
