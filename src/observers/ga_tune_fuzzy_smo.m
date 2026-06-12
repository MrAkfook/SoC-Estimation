function ga_tune_fuzzy_smo()
%% ga_tune_fuzzy_smo.m
% Genetic-algorithm tuning of the fuzzy sliding-mode SoC observer.
%
% GENOME (6 genes, bounds in PRM below):
%   1  c_s   - inner MF centre of input s     (NS/PS at +/-c, ZE at 0, NB/PB at +/-1)
%   2  c_ds  - inner MF centre of input sdot
%   3  c_u   - inner MF centre of output u
%   4  s_scale  (V)    - normalisation of the sliding surface
%   5  ds_scale (V/s)  - normalisation of the filtered surface trend
%   6  L_max   (/s)    - max SoC correction rate
% The 25-rule skew-diagonal base is kept fixed; the GA shapes the geometry.
%
% METHODOLOGY (mirrors the ECM identification): fitness is evaluated on the
% DST wrong-init recovery; the tuned controller is then VALIDATED on FUDS,
% which the GA never sees. Fitness J = 0.02*t_settle(s) + 2*RMSE(%) + 4*chat(%).
%
% SPEED: per candidate, the Mamdani surface is evaluated ONCE on a 41x41 grid
% (vectorised evalfis) and used as a griddedInterpolant inside the observer
% loop -- identical to evalfis to within bilinear-interpolation error.
%
% Hand-rolled GA (tournament selection, blend crossover, Gaussian mutation,
% elitism) -- the Global Optimization Toolbox is not installed.

clear; clc; rng(1);                      % reproducible
src  = fileparts(fileparts(mfilename('fullpath')));   % .../src
root = fileparts(src); addpath(genpath(src));
data = fullfile(root, 'data');
pDir = fullfile(root, 'results', 'params');
fDir = fullfile(root, 'results', 'figures');
rDir = fullfile(root, 'results', 'runs');
if ~isfolder(rDir), mkdir(rDir); end

%% ---- fixed problem data --------------------------------------------
P = load(fullfile(pDir, 'thevenin_params_25C.mat'));
R0=P.R0; R1=P.R1; tau1=P.tau1; R2=P.R2; tau2=P.tau2; Q_Ah=P.Q_Ah;
S = load(fullfile(pDir, 'ocv_soc_25C.mat'));
ocvF = griddedInterpolant(S.soc_grid, S.ocv_grid, 'pchip', 'nearest');
eta = 1.0; SoC0_true = 0.80; SoC_hat0 = 0.50;

dst  = calce_load_dynamic(fullfile(data, '11_05_2015_SP20-2_DST_80SOC.xls'));
fuds = calce_load_dynamic(fullfile(data, '11_06_2015_SP20-2_FUDS_80SOC.xls'));
dst.SoC  = SoC0_true - eta*cumsum(dst.I .*dst.dt) /(3600*Q_Ah);
fuds.SoC = SoC0_true - eta*cumsum(fuds.I.*fuds.dt)/(3600*Q_Ah);

% normalised grid for the surface LUT
gs = linspace(-1,1,41); [GS,GD] = ndgrid(gs,gs);
evopt = evalfisOptions('NumSamplePoints',101);

%% ---- GA setup --------------------------------------------------------
%        c_s    c_ds   c_u    s_scale  ds_scale  L_max
lbnd = [ 0.15,  0.15,  0.15,  0.010,   0.005,    5e-3 ];
ubnd = [ 0.85,  0.85,  0.85,  0.150,   0.060,    5e-2 ];
g0   = [ 0.50,  0.50,  0.50,  0.050,   0.020,    2e-2 ];   % hand-tuned baseline

POP = 24; GENS = 25; ELITE = 2; TOURN = 3; PMUT = 0.30;
ngene = numel(g0);

pop = lbnd + rand(POP,ngene).*(ubnd-lbnd);
pop(1,:) = g0;                                  % seed the baseline
fit = arrayfun(@(i) fitness(pop(i,:)), (1:POP)');
fprintf('--- GA tuning fuzzy SMO on DST (pop %d, %d generations) ---\n', POP, GENS);
fprintf('gen %2d: best J = %.4f  mean J = %.4f\n', 0, min(fit), mean(fit));

bestJ = zeros(GENS,1);
for gen = 1:GENS
    sigma = 0.15*(ubnd-lbnd)*0.95^gen;          % decaying mutation step
    [~, ord] = sort(fit);
    newpop = pop(ord(1:ELITE),:);               % elitism
    while size(newpop,1) < POP
        pa = pop(tourn(fit,TOURN),:); pb = pop(tourn(fit,TOURN),:);
        alpha = -0.4 + 1.8*rand(1,ngene);       % blend (BLX-0.4)
        child = pa + alpha.*(pb - pa);
        mut = rand(1,ngene) < PMUT;
        child(mut) = child(mut) + sigma(mut).*randn(1,nnz(mut));
        newpop(end+1,:) = min(max(child,lbnd),ubnd); %#ok<AGROW>
    end
    pop = newpop;
    fit = [fit(ord(1:ELITE)); arrayfun(@(i) fitness(pop(i,:)), (ELITE+1:POP)')];
    bestJ(gen) = min(fit);
    fprintf('gen %2d: best J = %.4f  mean J = %.4f\n', gen, min(fit), mean(fit));
end
[~, ib] = min(fit); gbest = pop(ib,:);

fprintf('\nBest genome:  c_s=%.3f  c_ds=%.3f  c_u=%.3f  s_scale=%.1f mV  ds_scale=%.1f mV/s  L_max=%.4f /s\n', ...
    gbest(1),gbest(2),gbest(3),gbest(4)*1e3,gbest(5)*1e3,gbest(6));
fprintf('Baseline genome: c=0.5 each, s_scale=50 mV, ds_scale=20 mV/s, L_max=0.02 /s\n');

%% ---- final evaluation: DST (train) and FUDS (validation) ------------
fisB = buildFIS(g0);     FB = makeLUT(fisB);
fisG = buildFIS(gbest);  FG = makeLUT(fisG);
writeFIS(fisG, fullfile(pDir, 'ga_fuzzy_smo_25C.fis'));

res = struct();
res.dst.base  = evalOn(dst,  FB, g0);
res.dst.ga    = evalOn(dst,  FG, gbest);
res.fuds.base = evalOn(fuds, FB, g0);
res.fuds.ga   = evalOn(fuds, FG, gbest);

fprintf('\n%-34s %12s %12s\n','metric','hand-tuned','GA-tuned');
prow = @(lab,a,b) fprintf('%-34s %12.3f %12.3f\n',lab,a,b);
prow('DST  (train) settle (s)',      res.dst.base.tc,        res.dst.ga.tc);
prow('DST  (train) RMSE (%)',        res.dst.base.rmse*100,  res.dst.ga.rmse*100);
prow('DST  (train) chatter (%)',     res.dst.base.chat,      res.dst.ga.chat);
prow('FUDS (valid) settle (s)',      res.fuds.base.tc,       res.fuds.ga.tc);
prow('FUDS (valid) RMSE (%)',        res.fuds.base.rmse*100, res.fuds.ga.rmse*100);
prow('FUDS (valid) max err (%)',     res.fuds.base.maxe*100, res.fuds.ga.maxe*100);
prow('FUDS (valid) chatter (%)',     res.fuds.base.chat,     res.fuds.ga.chat);
prow('FUDS mean |u| (mSoC/s)',       res.fuds.base.eff*1e3,  res.fuds.ga.eff*1e3);

save(fullfile(pDir, 'ga_fuzzy_result_25C.mat'), 'gbest','g0','bestJ','res','lbnd','ubnd');

%% ---- plots -----------------------------------------------------------
figure('Name','GA-tuned fuzzy SMO','Position',[80 80 980 780]);
subplot(3,1,1);
  plot(1:GENS, bestJ, 'ko-','LineWidth',1.2); grid on;
  xlabel('generation'); ylabel('best fitness J');
  title('GA convergence (fitness on DST wrong-init recovery)');
subplot(3,1,2);
  plot(fuds.t, fuds.SoC*100,'k','LineWidth',1.5); hold on;
  plot(fuds.t, res.fuds.base.SoC*100,'b-.','LineWidth',1.0);
  plot(fuds.t, res.fuds.ga.SoC*100,'r--','LineWidth',1.2); grid on; hold off;
  ylabel('SoC (%)'); xlim([0 fuds.t(end)]);
  legend('reference','hand-tuned fuzzy','GA-tuned fuzzy','Location','northeast');
  title(sprintf('FUDS validation: settle %.0f s -> %.0f s', res.fuds.base.tc, res.fuds.ga.tc));
subplot(3,1,3);
  plot(fuds.t,(res.fuds.base.SoC-fuds.SoC)*100,'b-.'); hold on;
  plot(fuds.t,(res.fuds.ga.SoC-fuds.SoC)*100,'r--'); grid on;
  yline(2,'k:'); yline(-2,'k:'); hold off;
  ylabel('SoC error (%)'); xlabel('time (s)'); ylim([-32 8]); xlim([0 fuds.t(end)]);
  legend('hand-tuned','GA-tuned','Location','southeast');
  title(sprintf('FUDS error -- RMSE %.2f%% -> %.2f%%', res.fuds.base.rmse*100, res.fuds.ga.rmse*100));
saveas(gcf, fullfile(fDir, 'ga_fuzzy_25C.png'));

figure('Name','GA-tuned control surface');
gensurf(fisG); title('GA-tuned fuzzy surface u(s, sdot)');
saveas(gcf, fullfile(fDir, 'ga_fuzzy_surface_25C.png'));
fprintf('\nSaved ga_fuzzy_smo_25C.fis, ga_fuzzy_result_25C.mat, ga_fuzzy_25C.png, ga_fuzzy_surface_25C.png\n');

%% ================= nested helpers (share problem data) ===============
function fis = buildFIS(g)
    cs=g(1); cd_=g(2); cu=g(3);
    fis = mamfis('Name','gaFuzzySMO','DefuzzificationMethod','centroid', ...
        'AndMethod','min','OrMethod','max', ...
        'ImplicationMethod','min','AggregationMethod','max');
    fis = addInput(fis,[-1 1],'Name','s');
    fis = addInput(fis,[-1 1],'Name','sdot');
    fis = addOutput(fis,[-1 1],'Name','u');
    fis = addMFs(fis,'s',cs);  fis = addMFs(fis,'sdot',cd_);  fis = addMFs(fis,'u',cu);
    tbl = [1 1 1 2 2; 1 2 2 2 3; 2 3 3 3 4; 3 4 4 4 5; 4 4 5 5 5];
    rl = zeros(25,5); k2=0;
    for a=1:5, for b=1:5, k2=k2+1; rl(k2,:)=[a b tbl(a,b) 1 1]; end, end
    fis = addRule(fis, rl);
end

function fis = addMFs(fis, varName, c)
    % centres [-1 -c 0 c 1], feet at neighbouring centres
    cc = [-1 -c 0 c 1]; nm = {'NB','NS','ZE','PS','PB'};
    for j2 = 1:5
        if j2==1,     prm = [-1-(1-c) -1 -c];
        elseif j2==5, prm = [c 1 1+(1-c)];
        else,         prm = [cc(j2-1) cc(j2) cc(j2+1)]; end
        fis = addMF(fis, varName, 'trimf', prm, 'Name', nm{j2});
    end
end

function F = makeLUT(fis)
    U = reshape(evalfis(fis, [GS(:) GD(:)], evopt), size(GS));
    F = griddedInterpolant(GS, GD, U, 'linear');
end

function [SoC_hat, u_hist] = runObs(prof2, F, g)
    s_sc=g(4); ds_sc=g(5); Lm=g(6);
    Np=numel(prof2.I); SoC_hat=zeros(Np,1); u_hist=zeros(Np,1);
    xs=SoC_hat0; v1=0; v2=0; sf=0; sPrev=0;
    Iv=prof2.I; dtv=prof2.dt; Vv=prof2.V;
    for k2=1:Np
        yk = ocvF(min(max(xs,0),1)) - R0*Iv(k2) - v1 - v2;
        s  = Vv(k2) - yk;
        if k2>1, sf = 0.9*sf + 0.1*(s - sPrev)/dtv(k2); end
        sPrev = s;
        u = Lm * F(max(min(s/s_sc,1),-1), max(min(sf/ds_sc,1),-1));
        SoC_hat(k2)=xs; u_hist(k2)=u;
        xs = xs - eta*Iv(k2)*dtv(k2)/(3600*Q_Ah) + u*dtv(k2);
        xs = max(min(xs,1),0);
        a1=exp(-dtv(k2)/tau1); a2=exp(-dtv(k2)/tau2);
        v1=a1*v1+R1*(1-a1)*Iv(k2); v2=a2*v2+R2*(1-a2)*Iv(k2);
    end
end

function [tc, rmse_p, maxe_p, ch] = score(prof2, SoC_hat)
    e = SoC_hat - prof2.SoC;
    ci = find(abs(e) < 0.02, 1);
    if isempty(ci), tc = NaN; rmse_p = 1; maxe_p = 1; ch = 10; return; end
    tc = prof2.t(ci);
    m = (prof2.t >= tc) & (prof2.SoC >= 0.05);
    rmse_p = sqrt(mean(e(m).^2));
    maxe_p = max(abs(e(m)));
    ch = sqrt(mean((SoC_hat - movmean(SoC_hat,21)).^2))*100;
end

function J = fitness(g)
    F = makeLUT(buildFIS(g));
    SoC_hat = runObs(dst, F, g);
    [tc, rmse_p, ~, ch] = score(dst, SoC_hat);
    if isnan(tc), J = 1e3; return; end
    J = 0.02*tc + 2*rmse_p*100 + 4*ch;
end

function r2 = evalOn(prof2, F, g)
    [SoC_hat, u_hist] = runObs(prof2, F, g);
    [r2.tc, r2.rmse, r2.maxe, r2.chat] = score(prof2, SoC_hat);
    r2.SoC = SoC_hat; r2.eff = mean(abs(u_hist));
end

function idx = tourn(f, k2)
    cand = randi(numel(f), k2, 1);
    [~, w] = min(f(cand)); idx = cand(w);
end
end
