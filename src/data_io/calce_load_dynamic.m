function prof = calce_load_dynamic(fn)
% Load a CALCE dynamic profile (DST / FUDS / US06 / BJDST) and return the
% dynamic portion only, with discharge-positive current.
%
% The raw files begin with preconditioning: CC-CV full charge, a long rest,
% a discharge that brings the cell to the target start-SoC, then a long rest.
% The dynamic profile is everything AFTER that final long relaxation rest,
% so it starts fully rested (RC voltages = 0).
%
% Returns struct with fields:
%   t   - time (s), zero-based, strictly increasing
%   I   - current (A), I > 0 = discharge
%   V   - terminal voltage (V)
%   dt  - per-sample timestep (s)
%   t_raw, I_raw, V_raw - the full untrimmed traces (discharge-positive)
%   i0  - index into the raw trace where the dynamic portion starts

    T  = calce_read_channels(fn);
    t  = T.('Test_Time(s)');
    I  = -T.('Current(A)');        % flip: raw discharge(-) -> model discharge(+)
    V  = T.('Voltage(V)');

    % --- find the last long relaxation rest; dynamic data follows it -----
    REST_I = 0.04; REST_T = 3000;
    isRest = abs(I) < REST_I;
    seg = [1; find(diff(isRest) ~= 0) + 1; numel(isRest)+1];
    i0 = 1;
    for j = 1:numel(seg)-1
        a = seg(j); b = seg(j+1)-1;
        if isRest(a) && (t(b) - t(a)) >= REST_T
            i0 = b + 1;            % first dynamic sample is just after the rest
        end
    end
    if i0 > numel(t), i0 = 1; end  % fallback: no precondition rest found

    prof.t_raw = t - t(1);
    prof.I_raw = I;
    prof.V_raw = V;
    prof.i0    = i0;

    tt = t(i0:end); II = I(i0:end); VV = V(i0:end);
    tt = tt - tt(1);
    prof.t  = tt;
    prof.I  = II;
    prof.V  = VV;
    prof.dt = [diff(tt); median(diff(tt))];
end
