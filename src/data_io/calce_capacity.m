function Q_Ah = calce_capacity(fn)
% Estimate cell capacity (Ah) from a CALCE initial-capacity test file.
% Returns the largest discharge-capacity reached in any single discharge
% step (the standard full 4.2 V -> 2.5 V discharge).
    T = calce_read_channels(fn);
    qd = T.('Discharge_Capacity(Ah)');
    si = T.('Step_Index');
    % Discharge-capacity resets per step; the rated capacity is the max
    % discharge throughput accumulated within one step.
    Q_Ah = 0;
    for s = unique(si)'
        m = si == s;
        Q_Ah = max(Q_Ah, max(qd(m)) - min(qd(m)));
    end
end
