function smo_fuzzy_observer()
%% smo_fuzzy_observer.m
% Fuzzy sliding-mode SoC observer for the 2nd-order Thevenin ECM, built with
% the Fuzzy Logic Toolbox (mamfis/evalfis), benchmarked against the
% fixed-gain SMO of smo_soc_observer.m on the same test: FUDS 25 C with a
% deliberately wrong initial SoC (50% vs true 80%).
%
% IDEA
%   The fixed-gain SMO uses  u = L_soc * sat(s/eps)  -- one gain must serve
%   both reaching (wants L large) and sliding (wants L small to avoid
%   chattering). The fuzzy controller schedules the correction from the
%   sliding surface s = V_meas - Vt_hat AND its trend sdot:
%     - |s| large and growing  -> full push (fast reaching)
%     - |s| large but shrinking-> moderate push (no overshoot)
%     - |s| small              -> tiny correction (no chattering)
%   Mamdani FIS: 5 triangular MFs per input, 25-rule skew-diagonal base,
%   centroid defuzzification. Output u in [-1,1], applied as
%     SoC_hat += L_max * u * dt        (injection on the SoC channel only)

clear; clc;
src  = fileparts(fileparts(mfilename('fullpath')));   % .../src
root = fileparts(src); addpath(genpath(src));
data = fullfile(root, 'data');
pDir = fullfile(root, 'results', 'params');
fDir = fullfile(root, 'results', 'figures');
rDir = fullfile(root, 'results', 'runs');
if ~isfolder(rDir), mkdir(rDir); end

%% ---- ECM parameters, OCV table, FUDS data --------------------------
P = load(fullfile(pDir, 'thevenin_params_25C.mat'));
R0=P.R0; R1=P.R1; tau1=P.tau1; R2=P.R2; tau2=P.tau2; Q_Ah=P.Q_Ah;
S = load(fullfile(pDir, 'ocv_soc_25C.mat'));
ocvFcn = @(soc) interp1(S.soc_grid, S.ocv_grid, min(max(soc,0),1), 'pchip');
eta = 1.0;

prof = calce_load_dynamic(fullfile(data, '11_06_2015_SP20-2_FUDS_80SOC.xls'));
t = prof.t; I = prof.I; V = prof.V; dt = prof.dt; N = numel(t);

SoC0_true = 0.80;  SoC_hat0 = 0.50;
SoC_ref = SoC0_true - eta*cumsum(I.*dt)/(3600*Q_Ah);

%% ---- build the Mamdani FIS -----------------------------------------
s_scale  = 0.05;     % V    -- |s| >= 50 mV counts as "big" (normalises input 1)
ds_scale = 0.02;     % V/s  -- normalises input 2 (filtered surface trend)
L_max    = 2e-2;     % /s   -- max correction rate (4x the fixed-gain L_soc)
L_fixed  = 5e-3;  epsBL = 0.005;   % baseline fixed-gain SMO (for comparison)

fis = mamfis('Name','fuzzySMO', ...
    'DefuzzificationMethod','centroid', ...
    'AndMethod','min','OrMethod','max', ...
    'ImplicationMethod','min','AggregationMethod','max');

mfN = {'NB','NS','ZE','PS','PB'};
ctr = [-1 -0.5 0 0.5 1];                 % MF centres on the normalised range
fis = addInput(fis, [-1 1], 'Name', 's');
fis = addInput(fis, [-1 1], 'Name', 'sdot');
fis = addOutput(fis, [-1 1], 'Name', 'u');
for j = 1:5
    lo = ctr(max(j-1,1)); mid = ctr(j); hi = ctr(min(j+1,5));
    if j==1,  prm = [-1.5 -1 -0.5]; elseif j==5, prm = [0.5 1 1.5];
    else,     prm = [lo mid hi]; end
    fis = addMF(fis, 's',    'trimf', prm, 'Name', mfN{j});
    fis = addMF(fis, 'sdot', 'trimf', prm, 'Name', mfN{j});
    fis = addMF(fis, 'u',    'trimf', prm, 'Name', mfN{j});
end

% Skew-diagonal rule table: rows = s (NB..PB), cols = sdot (NB..PB).
% Sign follows s (s>0 means SoC_hat too low -> push up); sdot modulates:
% error growing (same sign as s) -> stronger, shrinking -> weaker.
tbl = [ 1 1 1 2 2 ;     % s NB : NB NB NB NS NS
        1 2 2 2 3 ;     % s NS : NB NS NS NS ZE
        2 3 3 3 4 ;     % s ZE : NS ZE ZE ZE PS   (mild anticipation)
        3 4 4 4 5 ;     % s PS : ZE PS PS PS PB
        4 4 5 5 5 ];    % s PB : PS PS PB PB PB
rules = zeros(25,5);  r = 0;
for is = 1:5
    for id = 1:5
        r = r+1;
        rules(r,:) = [is id tbl(is,id) 1 1];   % [in1 in2 out weight AND]
    end
end
fis = addRule(fis, rules);
writeFIS(fis, fullfile(pDir, 'fuzzy_smo_25C.fis'));

evopt = evalfisOptions('NumSamplePoints', 101);

%% ---- run BOTH observers from the same wrong init -------------------
[SoC_fz, Vt_fz, u_fz] = run_smo(true);
[SoC_fx, Vt_fx, u_fx] = run_smo(false);

%% ---- metrics --------------------------------------------------------
[tc_fz, rmse_fz, maxe_fz] = metrics(SoC_fz);
[tc_fx, rmse_fx, maxe_fx] = metrics(SoC_fx);
% chattering index: RMS of the high-frequency component of the estimate
chat = @(x) sqrt(mean((x - movmean(x,21)).^2))*100;   % in % SoC
ch_fz = chat(SoC_fz);  ch_fx = chat(SoC_fx);

fprintf('--- Fuzzy SMO vs fixed-gain SMO  (FUDS 25 C, init 50%% vs true 80%%) ---\n');
fprintf('%-28s %12s %12s\n','metric','fixed-gain','fuzzy');
fprintf('%-28s %12.0f %12.0f\n','settling time to <2%  (s)', tc_fx, tc_fz);
fprintf('%-28s %12.3f %12.3f\n','post-conv SoC RMSE   (%)', rmse_fx*100, rmse_fz*100);
fprintf('%-28s %12.3f %12.3f\n','post-conv SoC max    (%)', maxe_fx*100, maxe_fz*100);
fprintf('%-28s %12.4f %12.4f\n','chattering index     (%)', ch_fx, ch_fz);
fprintf('%-28s %12.4f %12.4f\n','mean |correction| (mSoC/s)', mean(abs(u_fx))*1e3, mean(abs(u_fz))*1e3);

save(fullfile(rDir, 'smo_fuzzy_result_25C.mat'), 't','SoC_ref','SoC_fz','SoC_fx', ...
     'u_fz','u_fx','tc_fz','tc_fx','rmse_fz','rmse_fx','ch_fz','ch_fx', ...
     's_scale','ds_scale','L_max');

%% ---- plots ----------------------------------------------------------
figure('Name','Fuzzy vs fixed-gain SMO','Position',[100 100 950 760]);
subplot(3,1,1);
  plot(t,SoC_ref*100,'k','LineWidth',1.5); hold on;
  plot(t,SoC_fx*100,'b-.','LineWidth',1.0);
  plot(t,SoC_fz*100,'r--','LineWidth',1.2); grid on; hold off;
  ylabel('SoC (%)'); xlim([0 t(end)]);
  legend('reference','fixed-gain SMO','fuzzy SMO','Location','northeast');
  title(sprintf('Wrong-init recovery: fixed settles %.0f s, fuzzy %.0f s', tc_fx, tc_fz));
subplot(3,1,2);
  plot(t,(SoC_fx-SoC_ref)*100,'b-.'); hold on;
  plot(t,(SoC_fz-SoC_ref)*100,'r--'); grid on;
  yline(2,'k:'); yline(-2,'k:'); hold off;
  ylabel('SoC error (%)'); ylim([-32 8]); xlim([0 t(end)]);
  legend('fixed-gain','fuzzy','Location','southeast');
  title(sprintf('Estimation error -- post-conv RMSE: fixed %.2f%%, fuzzy %.2f%%', ...
        rmse_fx*100, rmse_fz*100));
subplot(3,1,3);
  plot(t,u_fx*1e3,'b-.'); hold on; plot(t,u_fz*1e3,'r--'); grid on; hold off;
  ylabel('correction (mSoC/s)'); xlabel('time (s)'); xlim([0 t(end)]);
  legend('fixed-gain','fuzzy','Location','northeast');
  title('Sliding injection: fuzzy is aggressive far from surface, quiet near it');
saveas(gcf, fullfile(fDir, 'smo_fuzzy_25C.png'));

figure('Name','Fuzzy control surface');
gensurf(fis); title('Fuzzy SMO control surface  u(s, sdot)');
saveas(gcf, fullfile(fDir, 'fuzzy_surface_25C.png'));
fprintf('\nSaved fuzzy_smo_25C.fis, smo_fuzzy_result_25C.mat, smo_fuzzy_25C.png, fuzzy_surface_25C.png\n');

%% ---- nested: one observer pass --------------------------------------
function [SoC_hat, Vt_hat, u_hist] = run_smo(useFuzzy)
    SoC_hat=zeros(N,1); Vt_hat=zeros(N,1); u_hist=zeros(N,1);
    xs=SoC_hat0; v1=0; v2=0; sf=0; sPrev=0;
    for k=1:N
        yk = ocvFcn(xs) - R0*I(k) - v1 - v2;
        s  = V(k) - yk;
        % low-pass filtered surface trend (raw diff is too noisy)
        if k>1, sf = 0.9*sf + 0.1*(s - sPrev)/dt(k); end
        sPrev = s;
        if useFuzzy
            sn  = max(min(s /s_scale ,1),-1);
            dsn = max(min(sf/ds_scale,1),-1);
            u   = L_max * evalfis(fis,[sn dsn],evopt);
        else
            u   = L_fixed * max(min(s/epsBL,1),-1);
        end
        SoC_hat(k)=xs; Vt_hat(k)=yk; u_hist(k)=u;
        xs = xs - eta*I(k)*dt(k)/(3600*Q_Ah) + u*dt(k);
        xs = max(min(xs,1),0);
        a1=exp(-dt(k)/tau1); a2=exp(-dt(k)/tau2);
        v1=a1*v1+R1*(1-a1)*I(k); v2=a2*v2+R2*(1-a2)*I(k);
    end
end

function [tConv, rmse_post, maxe_post] = metrics(SoC_hat)
    e = SoC_hat - SoC_ref;
    ci = find(abs(e) < 0.02, 1);
    if isempty(ci), tConv = NaN; else, tConv = t(ci); end
    m = (t >= tConv) & (SoC_ref >= 0.05);
    rmse_post = sqrt(mean(e(m).^2));
    maxe_post = max(abs(e(m)));
end
end
