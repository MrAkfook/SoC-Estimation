function smo_capacity_test()
%% smo_capacity_test.m
% Robustness of the sliding-mode SoC observer to a WRONG cell capacity.
% The observer is given a mis-scaled Q_Ah (+/-5%, +/-10%); the reference is
% Coulomb counting with the TRUE capacity and true initial SoC. For each
% mismatch we compare:
%   - open-loop Coulomb counting with the wrong Q  (drifts with throughput)
%   - the SMO with the wrong Q                       (voltage feedback corrects)
% Both start from the CORRECT initial SoC, so any divergence is purely the
% capacity error -- isolating the capacity effect from initial-condition
% rejection (already demonstrated in smo_soc_observer.m).

clear; clc;
src  = fileparts(fileparts(mfilename('fullpath')));   % .../src
root = fileparts(src); addpath(genpath(src));
data = fullfile(root, 'data');
pDir = fullfile(root, 'results', 'params');
fDir = fullfile(root, 'results', 'figures');
rDir = fullfile(root, 'results', 'runs');
if ~isfolder(rDir), mkdir(rDir); end

P = load(fullfile(pDir, 'thevenin_params_25C.mat'));
R0=P.R0; R1=P.R1; tau1=P.tau1; R2=P.R2; tau2=P.tau2; Q_true=P.Q_Ah;
S = load(fullfile(pDir, 'ocv_soc_25C.mat'));
ocvFcn = @(soc) interp1(S.soc_grid, S.ocv_grid, min(max(soc,0),1), 'pchip');
eta = 1.0; L_soc = 5e-3; epsBL = 0.005;

prof = calce_load_dynamic(fullfile(data, '11_06_2015_SP20-2_FUDS_80SOC.xls'));
t = prof.t; I = prof.I; V = prof.V; dt = prof.dt;

SoC0 = 0.80;
SoC_ref = SoC0 - eta*cumsum(I.*dt)/(3600*Q_true);   % truth (correct Q)
valid   = SoC_ref >= 0.05;                            % ECM-valid window

factors = [0.90 0.95 1.00 1.05 1.10];
fprintf('--- SMO capacity-mismatch robustness (FUDS, 25 C) ---\n');
fprintf('True Q = %.3f Ah, correct initial SoC = %.2f\n\n', Q_true, SoC0);
fprintf('%6s %8s | %-22s | %-22s\n','dQ','Q_obs','OPEN-LOOP count','SMO (feedback)');
fprintf('%6s %8s | %9s %11s | %9s %11s\n','','','RMSE%','final err%','RMSE%','final err%');

store = struct();
for i = 1:numel(factors)
    Q = Q_true*factors(i);
    SoC_ol  = run_obs(I,V,dt,Q,SoC0,R0,R1,tau1,R2,tau2,ocvFcn,eta,L_soc,epsBL,false);
    SoC_smo = run_obs(I,V,dt,Q,SoC0,R0,R1,tau1,R2,tau2,ocvFcn,eta,L_soc,epsBL,true);
    eOL  = SoC_ol  - SoC_ref;  eSMO = SoC_smo - SoC_ref;
    rmseOL  = sqrt(mean(eOL(valid).^2))*100;   finOL  = eOL(end)*100;
    rmseSMO = sqrt(mean(eSMO(valid).^2))*100;  finSMO = eSMO(end)*100;
    fprintf('%+5.0f%% %8.3f | %9.2f %11.2f | %9.2f %11.2f\n', ...
        (factors(i)-1)*100, Q, rmseOL, finOL, rmseSMO, finSMO);
    store(i).f=factors(i); store(i).ol=SoC_ol; store(i).smo=SoC_smo;
end

%% ---- plot the +/-10% cases ----------------------------------------
figure('Name','SMO capacity robustness (FUDS, 25 C)','Position',[100 100 950 620]);
subplot(2,1,1); hold on; grid on;
  plot(t, SoC_ref*100,'k','LineWidth',1.6);
  cP = store(factors==1.10); cM = store(factors==0.90);
  plot(t, cP.ol*100,'b:','LineWidth',1.1);
  plot(t, cM.ol*100,'c:','LineWidth',1.1);
  plot(t, cP.smo*100,'r--','LineWidth',1.3);
  plot(t, cM.smo*100,'m--','LineWidth',1.3); hold off;
  ylabel('SoC (%)');
  legend('reference (true Q)','open-loop +10% Q','open-loop -10% Q', ...
         'SMO +10% Q','SMO -10% Q','Location','northeast');
  title('SoC estimate with +/-10% capacity error: open-loop drifts, SMO holds');
subplot(2,1,2); hold on; grid on;
  plot(t, (cP.ol-SoC_ref)*100,'b:','LineWidth',1.1);
  plot(t, (cM.ol-SoC_ref)*100,'c:','LineWidth',1.1);
  plot(t, (cP.smo-SoC_ref)*100,'r--','LineWidth',1.3);
  plot(t, (cM.smo-SoC_ref)*100,'m--','LineWidth',1.3); hold off;
  ylabel('SoC error (%)'); xlabel('time (s)');
  legend('OL +10%','OL -10%','SMO +10%','SMO -10%','Location','southwest');
  title('Estimation error vs reference');
saveas(gcf, fullfile(fDir, 'smo_capacity_25C.png'));
fprintf('\nSaved smo_capacity_25C.png\n');
end

function SoC = run_obs(I,V,dt,Q,SoC0,R0,R1,tau1,R2,tau2,ocvFcn,eta,L_soc,epsBL,useFB)
% Forward run of the observer. useFB=false gives pure open-loop Coulomb count.
    N=numel(I); SoC=zeros(N,1);
    xs=SoC0; v1=0; v2=0;
    for k=1:N
        yk = ocvFcn(xs) - R0*I(k) - v1 - v2;
        c  = 0;
        if useFB, c = max(min((V(k)-yk)/epsBL,1),-1); end
        SoC(k)=xs;
        xs = xs - eta*I(k)*dt(k)/(3600*Q) + L_soc*c*dt(k);
        xs = max(min(xs,1),0);
        a1=exp(-dt(k)/tau1); a2=exp(-dt(k)/tau2);
        v1=a1*v1+R1*(1-a1)*I(k); v2=a2*v2+R2*(1-a2)*I(k);
    end
end
