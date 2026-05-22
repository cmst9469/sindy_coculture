clear; clc; close all;

% ============================================================
% M3 full SINDy model reproduction script for repository release
% - Input format: datasheet_repo.xlsx with header row
% - SINDy equations are identified for D--I metabolites:
%   acetate, ethanol, isopropanol, butyrate, acetone, butanol
% ============================================================

file = "datasheet_repo.xlsx";
startRow = 2;

% --- load metabolites + reconstructed cell populations ---
S = loadSignalsFromExcel(file, startRow);
lambda = 0.25;
nIter  = 10;

% =========================
% Fixed process params
% =========================
D_total = 1/12;         % 1/hr (given)
F_feed  = 0.3;          % L/hr (given)
bleed_frac = 0.10;      % 10% of feed (given)
D_met = (1 - bleed_frac) * D_total;   % 0.9 * D_total

% Feed concentrations (given)
MW_glc = 180.156;  % g/mol
MW_fru = 180.156;  % g/mol

Cglc_in_mM = (80 / MW_glc) * 1e3;  % 80 g/L -> mM
Cfru_in_mM = (5  / MW_fru) * 1e3;  % 5 g/L  -> mM
Cbut_in_mM = 30;                   % mM

% =========================
% Indexing
% =========================
idx = 1:(numel(S.t)-1);
t  = S.t(idx);
dt = S.dt(idx);

% --- 8 entries (B~I): [glc fru ace etoh ipo buty acn buoh] ---
Xdata = [S.B, S.C, S.D, S.E, S.F, S.G, S.H, S.I];    % (N x 8)

labels = {'B glucose','C fructose','D acetate','E ethanol', ...
          'F isopropanol','G butyrate','H acetone','I butanol'};

met_state_name = {'[B]','[C]','[D]','[E]','[F]','[G]','[H]','[I]'};
targetIdx = 3:8;

% --- smoothing and derivative estimation ---
Xsm = Xdata;
for j = 1:8
    Xsm(:,j) = smoothdata(Xdata(:,j),'sgolay',11);
end

dXdt_raw_full = zeros(size(Xsm));   % (N x 8)
for j = 1:8
    dXdt_raw_full(:,j) = gradient(Xsm(:,j), S.t);  % (N x 1)
end

dXdt_raw = dXdt_raw_full(idx,:);    % (N-1 x 8)

% =========================
% Known transport term
% dS_j/dt = D_met*(S_j,in - S_j) + R_j(x)
% SINDy identifies only unknown biological part, R_j(x).
% =========================
Cin = zeros(1,8);
Cin(1) = Cglc_in_mM;  % glucose
Cin(2) = Cfru_in_mM;  % fructose
Cin(6) = Cbut_in_mM;  % butyrate

dXdt_known_data = D_met * (Cin - Xsm(idx,:));          % (N-1 x 8)
dXdt_unknown = dXdt_raw - dXdt_known_data;             % (N-1 x 8)

% =========================
% Physiologically informed candidate library
% =========================
featF = {
    @(S) ones(size(S.t))

    % 1st-order states
    @(S) S.B            % glucose
    @(S) S.C            % fructose
    @(S) S.D            % acetate
    @(S) S.E            % ethanol
    @(S) S.F            % isopropanol
    @(S) S.G            % butyrate
    @(S) S.H            % acetone
    @(S) S.I            % butanol

    % pH --> H+ concentration (uM)
    @(S) 1e6 * 10.^(-S.J)           % pH
    @(S) 1e6 * 10.^(-S.J) .* S.B    % pH 

    % active growth
    @(S) S.K .* S.O                 % mu_ac * X_cac_act
    @(S) S.L .* S.P                 % mu_lj * X_clj_act

    % active maintenance
    @(S) S.O     % X_cac_act
    @(S) S.P     % X_clj_act

    % dormant activity
    @(S) S.Q     % X_cac_dorm
    @(S) S.R     % X_clj_dorm

    % acid (-ate) -> solvent (-one)
    @(S) S.D .* S.O .* 1./(1 + S.M)            % active  Cac - acetate  > acetone
    @(S) S.D .* S.Q .* 1./(1 + S.M)            % dormant Cac - acetate  > acetone
    @(S) S.D .* S.O .* S.M./(1 + S.M)          % active  Cac - acetate  > acetone
    @(S) S.D .* S.Q .* S.M./(1 + S.M)          % dormant Cac - acetate  > acetone
    @(S) S.G .* S.O .* 1./(1 + S.M)            % active  Cac - butyrate > butanol
    @(S) S.G .* S.Q .* 1./(1 + S.M)            % active  Cac - butyrate > butanol
    @(S) S.D .* S.P .* 1./(1 + S.N)            % active  Clj - acetate  > acetone
    @(S) S.D .* S.R .* 1./(1 + S.N)            % dormant Clj - acetate  > acetone
    @(S) S.H .* S.P .* 1./(1 + S.N)            % active  Clj - acetate  > acetone
    @(S) S.H .* S.R .* 1./(1 + S.N)            % dormant Clj - acetate  > acetone

    % acetone > IPA
    @(S) S.H .* S.O                            % active  Cac - acetone  > IPA
    @(S) S.H .* S.Q                            % dormant Cac - acetone  > IPA

    % consumption
    @(S) S.B .* S.O                            % glucose x cac cross term
};

[Theta_raw, names] = buildThetaFromFuncs(S, featF, "crop", idx);  % (N-1 x p)

% --- clean rows (drop NaN/Inf across Theta and dXdt_unknown) ---
mask = all(isfinite(Theta_raw),2) & all(isfinite(dXdt_unknown),2);
Theta = Theta_raw(mask,:);
Y     = dXdt_unknown(mask,:);   % (n_clean x 8)

% =========================
% Build masks per equation (by feature NAMES)
% =========================
p = numel(names);
m = size(Y,2);

getCols = @(allowList) find(ismember(string(names), string(allowList)));

allow = cell(1,8);

% Acetate (D)
allow{3} = {'1','1e6*10^(-[J])','[K]*[O]','[O]','[Q]','[D]*[O]*1/(1+[M])','[D]*[Q]*1/(1+[M])','[D]*[P]*1/(1+[N])','[D]*[R]*1/(1+[N])'};

% Ethanol (E)
allow{4} = {'1','[B]','[D]','[H]','[R]','[P]','[K]*[O]','[O]','[Q]','[D]*[O]*1/(1+[M])','[D]*[Q]*1/(1+[M])'};

% Isopropanol (F)
allow{5} = {'[H]','[L]*[P]','[P]','[R]','[H]*[P]*1/(1+[N])','[H]*[R]*1/(1+[N])'};

% Butyrate (G)
allow{6} = {'1','[B]','[I]','1e6*10^(-[J])','[K]*[O]','[O]','[Q]','[G]*[O]*1/(1+[M])','[G]*[Q]*1/(1+[M])'};

% Acetone (H)
allow{7} = {'1','[B]','[D]','1e6*10^(-[J])','[K]*[O]','[L]*[P]','[O]','[Q]','[P]','[R]','[D]*[O]*[M]/(1+[M])','[D]*[Q]*[M]/(1+[M])','[H]*[P]*1/(1+[N])','[H]*[R]*1/(1+[N])'};

% Butanol (I)
allow{8} = {'1','[G]','1e6*10^(-[J])','[K]*[O]','[Q]','[O]','[G]*[O]*1/(1+[M])','[G]*[Q]*1/(1+[M])'};

% Convert allow-lists to column indices
allowedCols = cell(m,1);
for j = targetIdx
    allowedCols{j} = getCols(allow{j});
    if isempty(allowedCols{j})
        error("No features selected for equation %d. Check allow-lists vs names.", j);
    end
end

% =========================
% SINDy with masks 
% =========================
Xi = zeros(p, m);

for j = targetIdx
    cols = allowedCols{j};

    % Fit only allowed columns for this equation
    Xi_sub = sindySTLSQ(Theta(:,cols), Y(:,j), lambda, nIter);

    % Store back into full Xi
    Xi(cols, j) = Xi_sub;
end

% =========================
% Derivative prediction (unknown part) on full length (N-1)
% =========================
dXdt_unknown_hat = Theta_raw * Xi;          % (N-1 x 8)

% =========================
% State reconstruction (Euler) with FLOW FEEDBACK using Xsim
% IMPORTANT: flow term must use Xsim, not data
% =========================
Xsim = Xdata;
Xsim(:,targetIdx) = NaN;
Xsim(1,targetIdx) = Xdata(1,targetIdx);

for k = 1:numel(idx)
    dudt = dXdt_unknown_hat(k,:);

    % known flow term uses current simulated state (feedback)
    dflow = D_met * (Cin - Xsim(k,:));

    % total derivative
    dXdt_k = dudt + dflow;

    Xsim(k+1,:) = Xsim(k,:) + S.dt(k) * dXdt_k;
    Xsim(k+1,:) = max(Xsim(k+1,:), 0);
end

% =========================
% Plots: state reconstruction
% =========================
fig = figure;
for j = targetIdx
    subplot(2, 3, j-2)
    plot(S.t, Xdata(:,j), 'LineWidth', 2); hold on;
    plot(S.t, Xsim(:,j),  'LineWidth', 2);
    grid on;
    xlim([0 266]);
    legend('data','sim','Location','best');
    plot_titles = {'Acetate','Ethanol','Isopropanol','Butyrate','Acetone','Butanol'};
    title(plot_titles{j-2}, 'FontSize', 12);
    xlabel('Time (hr)', 'FontSize', 11, 'FontWeight', 'bold');
    ylabel('Concentration (mM)', 'FontSize', 12, 'FontWeight', 'bold');
end

% =========================
% Print selected terms per metabolite (INCLUDING FIXED FLOW TERMS)
% =========================

% Map metabolite index -> its state name string used in names
for j = targetIdx
    fprintf("\n=== %s selected terms (with fixed flow) ===\n", labels{j});

    % ---- (1) Fixed flow contribution ----
    % constant part
    if abs(D_met*Cin(j)) > 0
        fprintf("% .6g * (FIXED) D_met*Cin\n", D_met*Cin(j));
    end
    % linear -D_met * X_j part
    fprintf("% .6g * (FIXED) %s\n", -D_met, met_state_name{j});

    % ---- (2) Learned (SINDy) terms ----
    for i = 1:size(Xi,1)
        if abs(Xi(i,j)) > 0
            fprintf("% .6g * %s\n", Xi(i,j), names{i});
        end
    end
end

% =========================
% Output directory
% =========================
scriptPath = mfilename('fullpath');

if isempty(scriptPath)
    % If the code is executed section-by-section or from command window
    baseDir = pwd;
else
    baseDir = fileparts(scriptPath);
end

outDir = fullfile(baseDir, 'outputs');

if ~isfolder(outDir)
    [ok, msg, msgID] = mkdir(outDir);
    if ~ok
        error('Failed to create output folder:\n%s\n%s: %s', outDir, msgID, msg);
    end
end

figPath = fullfile(outDir, 'M3_DI_trajectory_fit.png');
saveas(fig, figPath);
fprintf('\nSaved result figure to:\n%s\n', figPath);