function S = loadSignalsFromExcel(file, startRow)
% loadSignalsFromExcel
%   Loads the processed dataset used by the repository version of the M3
%   SINDy model.
%   startRow should point to the first data row.
%   For datasheet_repo.xlsx provided, use startRow = 2.

    range = sprintf("A%d:R600", startRow);
    T = readtable(file, "Range", range, "ReadVariableNames", false);

    % Remove trailing empty rows based on time column.
    timeCol = T{:,1};
    last = find(~isnan(timeCol), 1, 'last');
    T = T(1:last,:);

    % Time & metabolite and cell concentrations.
    S.t = T{:,1};
    
    S.B = T{:,2};       % glucose
    S.C = T{:,3};       % fructose
    S.D = T{:,4};       % acetate
    S.E = T{:,5};       % ethanol
    S.F = T{:,6};       % isopropanol
    S.G = T{:,7};       % butyrate
    S.H = T{:,8};       % acetone
    S.I = T{:,9};       % butanol
    
    S.J = T{:,10};      % pH

    S.K = T{:,11};      % mu_Cac
    S.L = T{:,12};      % mu_Clj

    S.M = T{:,13};      % Pmix_cac
    S.N = T{:,14};      % Pmix_clj

    S.O = T{:,15};      % XCaca
    S.P = T{:,16};      % XClja
    S.Q = T{:,17};      % XCacd
    S.R = T{:,18};      % XCljd

    S.dt = [diff(S.t); S.t(end)-S.t(end-1)];
end
