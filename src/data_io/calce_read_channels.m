function T = calce_read_channels(fn)
% Read a CALCE/Arbin workbook and return the concatenated time-series table.
% Picks every sheet that contains a 'Voltage(V)' column (the data channels),
% concatenates them, sorts by Test_Time(s), and drops duplicate timestamps.
% Handles the CALCE dynamic-profile files that are OOXML mislabeled as ".xls":
% if readtable rejects the extension, it is copied to a temp ".xlsx" first.
    try
        sh = sheetnames(fn);
    catch
        fn = local_xlsx_copy(fn);
        sh = sheetnames(fn);
    end
    tbls = {};
    for i = 1:numel(sh)
        try
            Ti = readtable(fn, 'Sheet', sh(i), 'VariableNamingRule', 'preserve');
        catch
            continue
        end
        if any(strcmp(Ti.Properties.VariableNames, 'Voltage(V)'))
            tbls{end+1} = Ti; %#ok<AGROW>
        end
    end
    if isempty(tbls)
        error('calce_read_channels:noData', 'No data channel found in %s', fn);
    end
    T = vertcat(tbls{:});
    [~, order] = sort(T.('Test_Time(s)'));
    T = T(order, :);
    [~, iu] = unique(T.('Test_Time(s)'), 'stable');
    T = T(iu, :);
end

function out = local_xlsx_copy(fn)
    out = [tempname '.xlsx'];
    copyfile(fn, out);
end
