function [soc_grid, ocv_grid, info] = calce_build_ocv(fn, outMat, makePlot, figPng)
% Build an OCV-SoC table from a CALCE Incremental-OCV test file.
%
% Protocol in the file: from full charge the cell is discharged in ~10%-SoC
% 1 A pulses, each followed by a ~2 h rest; then from empty it is charged in
% ~10% pulses with 2 h rests. The relaxed (end-of-rest) voltage after each
% pulse is an OCV point. We collect the discharge branch and the charge
% branch separately and AVERAGE them on a common SoC grid to cancel
% hysteresis (per the extraction brief).
%
% SoC for the table is normalised to the full discharge throughput measured
% in THIS test (4.2 V -> 2.5 V), so the table spans SoC in [0,1] exactly.
%
% Outputs: column vectors soc_grid (0..1) and ocv_grid (V); info struct with
% the raw branch points. Optionally saves <outMat> and draws a sanity plot.

    if nargin < 3, makePlot = false; end
    if nargin < 4, figPng = ''; end      % where to save the sanity plot

    T  = calce_read_channels(fn);
    t  = T.('Test_Time(s)');
    I  = T.('Current(A)');      % raw: charge +, discharge -
    V  = T.('Voltage(V)');
    qc = T.('Charge_Capacity(Ah)');
    qd = T.('Discharge_Capacity(Ah)');

    % --- segment into contiguous runs of constant operating mode ---------
    REST_I  = 0.04;     % |I| below this (A) is a rest
    REST_T  = 3000;     % a rest longer than this (s) is an OCV relaxation
    PULSE_I = 0.5;      % |I| above this (A) is a charge/discharge pulse
    PULSE_Q = 0.05;     % min capacity change (Ah) for a counted pulse

    mode = zeros(size(I));            % -1 discharge, +1 charge, 0 rest
    mode(I >  PULSE_I) =  1;
    mode(I < -PULSE_I) = -1;
    seg = [1; find(diff(mode) ~= 0) + 1; numel(mode)+1];

    q_removed = 0;        % Ah discharged from full (full = SoC 1)
    lastBranch = 'd';     % branch the next rest belongs to
    pts = struct('soc', {}, 'ocv', {}, 'branch', {});

    for j = 1:numel(seg)-1
        a = seg(j); b = seg(j+1)-1;
        m = mode(a);
        dur = t(b) - t(a);
        if m == -1                                   % discharge pulse
            q_removed = q_removed + (max(qd(a:b)) - min(qd(a:b)));
            lastBranch = 'd';
        elseif m == 1                                % charge pulse
            q_removed = q_removed - (max(qc(a:b)) - min(qc(a:b)));
            lastBranch = 'c';
        else                                         % rest
            if dur >= REST_T
                pts(end+1) = struct('soc', q_removed, ...   %#ok<AGROW> raw Ah for now
                    'ocv', V(b), 'branch', lastBranch);
            end
        end
    end

    rawQ = [pts.soc];                 % cumulative Ah-removed at each OCV point
    Qfull = max(rawQ);                % full discharge throughput (4.2->2.5 V)
    soc   = 1 - rawQ / Qfull;         % normalise to [0,1]
    ocv   = [pts.ocv];
    isD   = strcmp({pts.branch}, 'd');

    soc_d = soc(isD);  ocv_d = ocv(isD);
    soc_c = soc(~isD); ocv_c = ocv(~isD);
    [soc_d, idx] = sort(soc_d); ocv_d = ocv_d(idx);
    [soc_c, idx] = sort(soc_c); ocv_c = ocv_c(idx);

    % --- average the two branches on a common grid -----------------------
    soc_grid = linspace(0, 1, 201)';
    vd = interp1(soc_d, ocv_d, soc_grid, 'pchip', NaN);
    vc = interp1(soc_c, ocv_c, soc_grid, 'pchip', NaN);
    ocv_grid = mean([vd, vc], 2, 'omitnan');   % average where both exist
    ocv_grid = fillmissing(ocv_grid, 'nearest');   % clamp ends to nearest valid
    ocv_grid = cummax(ocv_grid);               % enforce monotonic non-decreasing

    info = struct('soc_d', soc_d(:), 'ocv_d', ocv_d(:), ...
                  'soc_c', soc_c(:), 'ocv_c', ocv_c(:), ...
                  'Qfull_Ah', Qfull, 'source', fn);

    if nargin >= 2 && ~isempty(outMat)
        save(outMat, 'soc_grid', 'ocv_grid', 'info');
        fprintf('OCV-SoC table saved to %s  (%d points, Qfull = %.3f Ah)\n', ...
                outMat, numel(soc_grid), Qfull);
    end

    if makePlot
        figure('Name', 'OCV-SoC table');
        plot(soc_d, ocv_d, 'bo-', soc_c, ocv_c, 'rs-', ...
             soc_grid, ocv_grid, 'k-', 'LineWidth', 1.2); grid on;
        xlabel('SoC'); ylabel('OCV (V)');
        legend('discharge branch', 'charge branch', 'averaged table', ...
               'Location', 'southeast');
        title('Incremental-OCV: branches and averaged OCV-SoC');
        if ~isempty(figPng)
            saveas(gcf, figPng);
        elseif nargin >= 2 && ~isempty(outMat)
            [d,n] = fileparts(outMat);
            saveas(gcf, fullfile(d, [n '.png']));
        end
    end
end
