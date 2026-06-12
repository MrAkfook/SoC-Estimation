function extract_thevenin_params()
%% extract_thevenin_params.m
% Second-order Thevenin ECM parameter identification for the CALCE
% INR 18650-20R (NMC) cell from a Dynamic Stress Test (DST) profile, with
% generalisation checked on the FUDS profile. Implements the task brief
% in thevenin_extraction_guideline.md.
%
% MODEL
%   V_t(k)   = OCV(SoC(k)) - R0*I(k) - V1(k) - V2(k)
%   V_i(k+1) = a_i*V_i(k) + R_i*(1-a_i)*I(k),  a_i = exp(-dt/tau_i), tau_i=R_i*C_i
%   SoC(k+1) = SoC(k) - eta*I(k)*dt/(3600*Q_Ah)        % I > 0 = discharge
% Optimised vector p = [R0, R1, tau1, R2, tau2];  C_i = tau_i / R_i.
% Requires the Optimization Toolbox (lsqnonlin).

clear; clc;
src  = fileparts(fileparts(mfilename('fullpath')));   % .../src
root = fileparts(src);                                % project root
addpath(genpath(src));
data = fullfile(root, 'data');
pDir = fullfile(root, 'results', 'params');
fDir = fullfile(root, 'results', 'figures');
if ~isfolder(pDir), mkdir(pDir); end
if ~isfolder(fDir), mkdir(fDir); end

%% 1) ----------------------- CONFIG (25 C, 80% SoC) -------------------
tempLabel = '25C';
dstFile   = fullfile(data, '11_05_2015_SP20-2_DST_80SOC.xls');
fudsFile  = fullfile(data, '11_06_2015_SP20-2_FUDS_80SOC.xls');
icOcvFile = fullfile(data, '12_2_2015_Incremental OCV test_SP20-1.xlsx');
capFile   = fullfile(data, '10_16_2015_Initial capacity_SP20-1.xlsx');
ocvMat    = fullfile(pDir, sprintf('ocv_soc_%s.mat', tempLabel));
ocvPng    = fullfile(fDir, sprintf('ocv_soc_%s.png', tempLabel));
SoC0      = 0.80;       % start SoC of the dynamic runs (set by precondition)
eta       = 1.0;        % coulombic efficiency
socFitMin = 0.05;       % exclude the deep-discharge knee (SoC<5%) from the fit:
                        % a constant-parameter ECM cannot model the end-of-discharge
                        % cliff (resistance rises sharply, OCV near-vertical), and
                        % including it distorts the parameters. The identified model
                        % is valid over the usable window where the observer operates.

%% 2) -------------------- PREREQUISITES -------------------------------
Q_Ah = calce_capacity(capFile);
fprintf('Cell capacity (initial-capacity test): Q_Ah = %.3f Ah\n', Q_Ah);

[soc_grid, ocv_grid] = calce_build_ocv(icOcvFile, ocvMat, true, ocvPng);
ocvFcn = @(soc) interp1(soc_grid, ocv_grid, min(max(soc,0),1), 'pchip');

%% 3) -------------------- LOAD DST (training) -------------------------
dst = calce_load_dynamic(dstFile);
fprintf('DST  dynamic portion: %d samples, %.0f s\n', numel(dst.t), dst.t(end));

% SoC reference by Coulomb counting (fixed during the fit)
dst.SoC = SoC0 - eta*cumsum(dst.I .* dst.dt) / (3600*Q_Ah);
fprintf('DST  SoC: start %.3f -> end %.3f\n', dst.SoC(1), dst.SoC(end));

% --- sign-convention sanity check: V_t < OCV during discharge ---------
k = find(dst.I > 0.5*max(dst.I), 1);
if ~isempty(k) && dst.V(k) > ocvFcn(dst.SoC(k))
    warning('Vt is ABOVE OCV during discharge -- current sign likely wrong.');
end

%% 4) -------------------------- FIT -----------------------------------
%         R0      R1     tau1    R2     tau2
p0 =  [ 0.030,  0.020,   10,   0.030,  200 ];
lb =  [ 1e-3,   1e-4,     1,   1e-4,    40 ];
ub =  [ 0.200,  0.200,   40,   0.200, 2000 ];

fitMask = dst.SoC >= socFitMin;     % fit over the usable SoC window only
resid = @(p) local_resid(p, dst, ocvFcn, fitMask);
opts = optimoptions('lsqnonlin', 'Display', 'iter', ...
        'MaxFunctionEvaluations', 5e3, 'MaxIterations', 1e3, ...
        'FunctionTolerance', 1e-9, 'StepTolerance', 1e-10);
p_hat = lsqnonlin(resid, p0, lb, ub, opts);

R0=p_hat(1); R1=p_hat(2); tau1=p_hat(3); R2=p_hat(4); tau2=p_hat(5);
C1 = tau1/R1; C2 = tau2/R2;

VfitDST = simulateVt(p_hat, dst.I, dst.dt, dst.SoC, ocvFcn);
eDST = VfitDST - dst.V;
rmseDST = sqrt(mean(eDST(fitMask).^2));          % windowed (training) error
maxeDST = max(abs(eDST(fitMask)));
rmseDSTfull = sqrt(mean(eDST.^2));               % whole profile incl. knee
maxeDSTfull = max(abs(eDST));

%% 5) ---------------- VALIDATION on FUDS (frozen params) --------------
fuds = calce_load_dynamic(fudsFile);
fuds.SoC = SoC0 - eta*cumsum(fuds.I .* fuds.dt) / (3600*Q_Ah);
VfitFUDS = simulateVt(p_hat, fuds.I, fuds.dt, fuds.SoC, ocvFcn);
eFUDS = VfitFUDS - fuds.V;
fudsMask = fuds.SoC >= socFitMin;
rmseFUDS = sqrt(mean(eFUDS(fudsMask).^2));       % windowed validation error
maxeFUDS = max(abs(eFUDS(fudsMask)));
rmseFUDSfull = sqrt(mean(eFUDS.^2));
maxeFUDSfull = max(abs(eFUDS));

%% 6) ---------------------- REPORT & CHECKS ---------------------------
fprintf('\n--- Identified 2nd-order Thevenin parameters (DST, %s) ---\n', tempLabel);
fprintf('  R0  = %7.4f ohm\n', R0);
fprintf('  R1  = %7.4f ohm   C1 = %8.0f F   (tau1 = %6.1f s)\n', R1, C1, tau1);
fprintf('  R2  = %7.4f ohm   C2 = %8.0f F   (tau2 = %6.1f s)\n', R2, C2, tau2);
fprintf('  Fit window: SoC >= %.0f%% (deep-discharge knee excluded)\n', socFitMin*100);
fprintf('  DST  TRAINING  (SoC>=%2.0f%%): RMSE = %5.2f mV   max = %6.2f mV\n', socFitMin*100, rmseDST*1e3, maxeDST*1e3);
fprintf('  DST  whole profile        : RMSE = %5.2f mV   max = %6.2f mV  (knee unmodelable)\n', rmseDSTfull*1e3, maxeDSTfull*1e3);
fprintf('  FUDS VALIDATION(SoC>=%2.0f%%): RMSE = %5.2f mV   max = %6.2f mV\n', socFitMin*100, rmseFUDS*1e3, maxeFUDS*1e3);
fprintf('  FUDS whole profile        : RMSE = %5.2f mV   max = %6.2f mV\n', rmseFUDSfull*1e3, maxeFUDSfull*1e3);

check_bound('R0', p_hat(1), lb(1), ub(1));
check_bound('R1', p_hat(2), lb(2), ub(2));
check_bound('tau1', p_hat(3), lb(3), ub(3));
check_bound('R2', p_hat(4), lb(4), ub(4));
check_bound('tau2', p_hat(5), lb(5), ub(5));

%% 7) ---------------------- SAVE & PLOT -------------------------------
paramFile = fullfile(pDir, sprintf('thevenin_params_%s.mat', tempLabel));
save(paramFile, 'R0','R1','C1','R2','C2','tau1','tau2','Q_Ah', ...
     'SoC0','socFitMin','rmseDST','rmseFUDS','rmseDSTfull','rmseFUDSfull','tempLabel');
% JSON for the downstream observer
jstr = jsonencode(struct('R0',R0,'R1',R1,'C1',C1,'R2',R2,'C2',C2, ...
    'tau1',tau1,'tau2',tau2,'Q_Ah',Q_Ah,'SoC0',SoC0,'socFitMin',socFitMin, ...
    'rmse_DST_mV',rmseDST*1e3,'rmse_FUDS_mV',rmseFUDS*1e3, ...
    'rmse_DST_full_mV',rmseDSTfull*1e3,'rmse_FUDS_full_mV',rmseFUDSfull*1e3, ...
    'temperature',tempLabel));
fid = fopen(fullfile(pDir, sprintf('thevenin_params_%s.json', tempLabel)),'w');
fprintf(fid, '%s', jstr); fclose(fid);
fprintf('\nSaved %s and matching .json\n', paramFile);

figure('Name', sprintf('DST Thevenin fit (%s)', tempLabel), 'Position',[100 100 900 700]);
subplot(3,1,1); plot(dst.t, dst.I); grid on; ylabel('I (A)');
    title(sprintf('DST current  (I>0 = discharge, %s)', tempLabel));
subplot(3,1,2); plot(dst.t, dst.V, 'k', dst.t, VfitDST, 'r--'); grid on;
    ylabel('V_t (V)'); legend('measured','model','Location','best');
    title(sprintf('Voltage fit  --  DST RMSE %.2f mV', rmseDST*1e3));
subplot(3,1,3); plot(dst.t, (VfitDST - dst.V)*1e3, 'b'); grid on;
    ylabel('error (mV)'); xlabel('time (s)');
saveas(gcf, fullfile(fDir, sprintf('thevenin_fit_%s.png', tempLabel)));

% FUDS validation figure
figure('Name', sprintf('FUDS validation (%s)', tempLabel), 'Position',[120 120 900 500]);
subplot(2,1,1); plot(fuds.t, fuds.V, 'k', fuds.t, VfitFUDS, 'r--'); grid on;
    ylabel('V_t (V)'); legend('measured','model','Location','best');
    title(sprintf('FUDS validation (frozen params)  --  RMSE %.2f mV', rmseFUDS*1e3));
subplot(2,1,2); plot(fuds.t, (VfitFUDS - fuds.V)*1e3, 'b'); grid on;
    ylabel('error (mV)'); xlabel('time (s)');
saveas(gcf, fullfile(fDir, sprintf('thevenin_fuds_%s.png', tempLabel)));

end

function r = local_resid(p, prof, ocvFcn, mask)
% Residual (model - measured) over the fit window only.
    Vt = simulateVt(p, prof.I, prof.dt, prof.SoC, ocvFcn);
    r  = Vt - prof.V;
    r  = r(mask);
end

function check_bound(name, val, lo, hi)
    rng = hi - lo;
    if val <= lo + 0.01*rng || val >= hi - 0.01*rng
        warning('Parameter %s = %.4g sits at a bound [%.4g, %.4g] -- possible mis-specification.', ...
                name, val, lo, hi);
    end
end
