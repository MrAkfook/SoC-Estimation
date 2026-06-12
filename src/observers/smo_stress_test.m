function smo_stress_test()
%% smo_stress_test.m
% Stress suite for the GA-tuned fuzzy sliding-mode SoC observer.
% All scenarios start from the WRONG initial SoC (50% vs true 80%) and are
% compared against an open-loop Coulomb counter fed the SAME corrupted
% signals -- so every row shows what the voltage feedback buys.
%
%  A) voltage measurement noise   1 / 5 / 10 mV RMS  (+20 mA current noise)
%  B) current-sensor bias         +/-50 mA (also corrupts the counter)
%  C) capacity mismatch           +/-10% wrong Q in the observer
%  D) temperature mismatch        25C-identified model run on 0C / 45C FUDS
%  E) combined worst case         +10% Q, 5 mV V-noise, +50 mA bias
%
% Reference SoC: Coulomb counting with the TRUE (clean) current and the
% per-run effective capacity. For 0C/45C the effective capacity is derived
% from the run's own throughput (the run spans 80% -> cutoff ~0%), since the
% cell's deliverable capacity shifts strongly with temperature.

clear; clc; rng(2);                  % reproducible noise
src  = fileparts(fileparts(mfilename('fullpath')));   % .../src
root = fileparts(src); addpath(genpath(src));
data = fullfile(root, 'data');
pDir = fullfile(root, 'results', 'params');
fDir = fullfile(root, 'results', 'figures');
rDir = fullfile(root, 'results', 'runs');
if ~isfolder(rDir), mkdir(rDir); end

%% ---- 25C model (identified) + GA-tuned fuzzy controller -------------
P = load(fullfile(pDir, 'thevenin_params_25C.mat'));
R0=P.R0; R1=P.R1; tau1=P.tau1; R2=P.R2; tau2=P.tau2; Q25=P.Q_Ah;
S = load(fullfile(pDir, 'ocv_soc_25C.mat'));
ocvF = griddedInterpolant(S.soc_grid, S.ocv_grid, 'pchip','nearest');
G = load(fullfile(pDir, 'ga_fuzzy_result_25C.mat'));
g = G.gbest;                          % [c_s c_ds c_u s_scale ds_scale L_max]
fis = readfis(fullfile(pDir, 'ga_fuzzy_smo_25C.fis'));
gs = linspace(-1,1,41); [GS,GD] = ndgrid(gs,gs);
U = reshape(evalfis(fis,[GS(:) GD(:)],evalfisOptions('NumSamplePoints',101)),size(GS));
F = griddedInterpolant(GS,GD,U,'linear');
eta=1.0; SoC0_true=0.80; SoC_hat0=0.50;

%% ---- profiles --------------------------------------------------------
fuds25 = calce_load_dynamic(fullfile(data,'11_06_2015_SP20-2_FUDS_80SOC.xls'));
fuds0  = calce_load_dynamic(fullfile(data,'02_25_2016_SP20-2_0C_FUDS_80SOC.xls'));
fuds45 = calce_load_dynamic(fullfile(data,'12_15_2015_SP20-2_45C_FUDS_80SOC.xls'));
Qeff = @(pr) sum(pr.I.*pr.dt)/3600 / SoC0_true;   % run spans 80% -> ~0%
Q0 = Qeff(fuds0); Q45 = Qeff(fuds45);
fuds25.ref = SoC0_true - eta*cumsum(fuds25.I.*fuds25.dt)/(3600*Q25);
fuds0.ref  = SoC0_true - eta*cumsum(fuds0.I .*fuds0.dt) /(3600*Q0);
fuds45.ref = SoC0_true - eta*cumsum(fuds45.I.*fuds45.dt)/(3600*Q45);
fprintf('Effective capacity: 25C %.3f Ah | 0C %.3f Ah (-%.0f%%) | 45C %.3f Ah (+%.0f%%)\n\n', ...
    Q25, Q0, (1-Q0/Q25)*100, Q45, (Q45/Q25-1)*100);

%% ---- scenario table ---------------------------------------------------
% run_case(profile, Q_obs, vNoise, iNoise, iBias) -> [smo, ol] structs
rows = {};

% reference ideal case for context
[smoI,olI] = run_case(fuds25, Q25, 0, 0, 0);
rows{end+1,1} = {'(ideal 25C, for reference)', smoI, olI};
% A) sensor noise (25C)
for vn = [0.001 0.005 0.010]
    [smo,ol] = run_case(fuds25, Q25, vn, 0.020, 0);
    rows{end+1,1} = {sprintf('A: V-noise %2.0f mV + I-noise 20 mA', vn*1e3), smo, ol};
end
% B) current bias (25C)
for ib = [0.05 -0.05]
    [smo,ol] = run_case(fuds25, Q25, 0, 0, ib);
    rows{end+1,1} = {sprintf('B: I-bias %+3.0f mA', ib*1e3), smo, ol};
end
% C) capacity mismatch (25C)
for qf = [0.90 1.10]
    [smo,ol] = run_case(fuds25, Q25*qf, 0, 0, 0);
    rows{end+1,1} = {sprintf('C: wrong Q %+3.0f%%', (qf-1)*100), smo, ol};
end
% D) temperature mismatch (25C model on 0C / 45C data)
[smo0, ol0] = run_case(fuds0,  Q25, 0, 0, 0);
rows{end+1,1} = {'D: 0C data, 25C model', smo0, ol0};
[smo45,ol45] = run_case(fuds45, Q25, 0, 0, 0);
rows{end+1,1} = {'D: 45C data, 25C model', smo45, ol45};
% E) combined worst case (25C)
[smoE,olE] = run_case(fuds25, Q25*1.10, 0.005, 0.020, 0.05);
rows{end+1,1} = {'E: +10%Q, 5mV noise, +50mA bias', smoE, olE};

%% ---- report -----------------------------------------------------------
fprintf('%-34s | %-25s | %-25s\n','scenario  (all wrong-init 50%)','GA-fuzzy SMO','open-loop counter');
fprintf('%-34s | %8s %8s %7s | %8s %8s %7s\n','','settle_s','RMSE%','final%','settle_s','RMSE%','final%');
fprintf('%s\n', repmat('-',1,100));
for r = 1:numel(rows)
    c = rows{r};
    fprintf('%-34s | %8.0f %8.2f %7.2f | %8.0f %8.2f %7.2f\n', c{1}, ...
        c{2}.tc, c{2}.rmse*100, c{2}.fin*100, c{3}.tc, c{3}.rmse*100, c{3}.fin*100);
end
fprintf('(settle = first entry into +/-2%% band; RMSE over settled & SoC>=5%%; NaN = never settles)\n');

results = rows; %#ok<NASGU>
save(fullfile(rDir, 'smo_stress_result_25C.mat'),'rows','g','Q0','Q45');

%% ---- figure: the two hardest cases ------------------------------------
figure('Name','SMO stress tests','Position',[80 80 980 740]);
subplot(2,1,1);
  plot(fuds0.t, fuds0.ref*100,'k','LineWidth',1.5); hold on;
  plot(fuds0.t, ol0.SoC*100,'b:','LineWidth',1.1);
  plot(fuds0.t, smo0.SoC*100,'r--','LineWidth',1.2); grid on; hold off;
  ylabel('SoC (%)'); xlim([0 fuds0.t(end)]);
  legend('reference (Q_{eff} 0C)','open-loop (25C Q)','GA-fuzzy SMO (25C model)','Location','northeast');
  title(sprintf('Temperature mismatch: 0C data with 25C model -- SMO RMSE %.2f%%, open-loop final %.1f%%', ...
        smo0.rmse*100, ol0.fin*100));
subplot(2,1,2);
  plot(fuds25.t, fuds25.ref*100,'k','LineWidth',1.5); hold on;
  plot(fuds25.t, olE.SoC*100,'b:','LineWidth',1.1);
  plot(fuds25.t, smoE.SoC*100,'r--','LineWidth',1.2); grid on; hold off;
  ylabel('SoC (%)'); xlabel('time (s)'); xlim([0 fuds25.t(end)]);
  legend('reference','open-loop','GA-fuzzy SMO','Location','northeast');
  title(sprintf('Combined worst case (+10%% Q, 5 mV noise, +50 mA bias) -- SMO RMSE %.2f%%, open-loop final %.1f%%', ...
        smoE.rmse*100, olE.fin*100));
saveas(gcf, fullfile(fDir, 'smo_stress_25C.png'));
fprintf('\nSaved smo_stress_result_25C.mat and smo_stress_25C.png\n');

%% ================= nested helpers ======================================
function [smo, ol] = run_case(pr, Q_obs, vN, iN, iB)
    N = numel(pr.I);
    Vm = pr.V + vN*randn(N,1);              % what the observer measures
    Im = pr.I + iN*randn(N,1) + iB;
    smo = pack(run_obs(pr, Vm, Im, Q_obs, true),  pr);
    ol  = pack(run_obs(pr, Vm, Im, Q_obs, false), pr);
end

function SoC_hat = run_obs(pr, Vm, Im, Q_obs, useFB)
    s_sc=g(4); ds_sc=g(5); Lm=g(6);
    N=numel(Im); SoC_hat=zeros(N,1);
    xs=SoC_hat0; v1=0; v2=0; sf=0; sPrev=0;
    for k=1:N
        u = 0;
        if useFB
            yk = ocvF(min(max(xs,0),1)) - R0*Im(k) - v1 - v2;
            s  = Vm(k) - yk;
            if k>1, sf = 0.9*sf + 0.1*(s - sPrev)/pr.dt(k); end
            sPrev = s;
            u = Lm * F(max(min(s/s_sc,1),-1), max(min(sf/ds_sc,1),-1));
        end
        SoC_hat(k)=xs;
        xs = xs - eta*Im(k)*pr.dt(k)/(3600*Q_obs) + u*pr.dt(k);
        xs = max(min(xs,1),0);
        a1=exp(-pr.dt(k)/tau1); a2=exp(-pr.dt(k)/tau2);
        v1=a1*v1+R1*(1-a1)*Im(k); v2=a2*v2+R2*(1-a2)*Im(k);
    end
end

function r = pack(SoC_hat, pr)
    % metrics over the ECM-valid window only (ref SoC >= 5%); the final
    % error is taken at the last valid sample (at the very end both the
    % estimate and the reference clamp to ~0, which would hide drift).
    e = SoC_hat - pr.ref;
    valid = pr.ref >= 0.05;
    kLast = find(valid, 1, 'last');
    ci = find(abs(e) < 0.02, 1);
    if isempty(ci) || pr.t(ci) >= pr.t(kLast)
        r.tc = NaN;                          % never (usefully) settles
        r.rmse = sqrt(mean(e(valid).^2));
    else
        r.tc = pr.t(ci);
        m = (pr.t >= r.tc) & valid;
        r.rmse = sqrt(mean(e(m).^2));
    end
    r.fin = e(kLast); r.SoC = SoC_hat;
end
end
