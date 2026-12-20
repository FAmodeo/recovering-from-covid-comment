function run_package(rundir, exportdir, steps)
% Run Stock and Watson's MATLAB scripts in one run folder, unchanged, and export the objects the comparison with the
% Python rebuild needs, at full precision (one .mat file per script; plain doubles, logicals and cellstr).
%   rundir    : run folder (a copy of the replication package, edited only as listed in setup_runs.sh)
%   exportdir : where the .mat exports go
%   steps     : cell array of step names (default: all), in the ReadMe's order
% One MATLAB process per run folder, so the folders' own m_functions never shadow each other.
if nargin < 3
    steps = {'data','monthly','quarterly','counterfactual','cshocks','fig14','andrews','trend','nfac'};
end
helpers = fullfile(fileparts(mfilename('fullpath')), '..', 'helpers');
addpath(helpers);
if ~exist(exportdir, 'dir'); mkdir(exportdir); end
M = fullfile(rundir, 'Matlab');
logf = fullfile(exportdir, 'run_log.txt');
fid = fopen(logf, 'a'); fprintf(fid, '%s  %s  MATLAB %s\n', datestr(now, 31), rundir, version); fclose(fid);
for k = 1:numel(steps)
    s = steps{k}; t0 = tic;
    try
        switch s
            case 'data'
                W = run_script(fullfile(M, 'Create_Data_Set'), 'CreateDataSet_Raw.m');
                X.Data_Set_m = W.Data_Set_m; X.Data_Set_q = W.Data_Set_q;
            case 'monthly'
                W = run_script(M, 'Factor_Model_monthly.m');
                X = pick(W, {'f_est_fs','g_est_fs','lambda_estimates','gamma_estimates','Data','i_cyclical','Sdesc', ...
                    'Sname','Icode_vec','Trans_code','calds','r2_f_by_date','r2_fg_by_date','r2_f','r2_fg', ...
                    'trace_r2_insample','f_g_resid_fs_ll','f_resid_fs','n_fac'});
            case 'quarterly'
                W = run_script(M, 'Factor_Model_quarterly.m');
                X = pick(W, {'f_est_fs','g_est_fs','lambda_estimates','gamma_estimates','Sdesc','Sname','calds','n_fac'});
                X.Sdev = W.Data.Sdev(:, 1);
            case 'counterfactual'
                W = run_script(M, 'VAR_Ftilde_CounterFactual.m');
                X = pick(W, {'f_est_fs','g_est_fs','f_g_fit_fs','f_g_fit_fs_cf','f1_est_fs','f2_est_fs','f2_est_fs_cf', ...
                    'g1_est_fs','g2_est_fs','g2_est_fs_cf','eta','rho_cc','rho_cf','b_vec','seps','Sdesc','calds','n_fac'});
                % Plotted lines, VAR_Ftilde_CounterFactual.m:141-158, recomputed from the workspace the script leaves
                for i_s = 1:numel(W.s_vec)
                    ii = find(W.Sdesc == W.s_vec{i_s});
                    sd = W.Data.Sdev(ii);
                    Y = W.Data.Std(:, ii)*sd;
                    XFG = W.f_g_fit_fs(:, ii)*sd;
                    XFG_cf = W.f_g_fit_fs_cf(:, ii)*sd;
                    Y_cf = Y + (XFG_cf - XFG);
                    ismpl = logical(smpl(W.calvec, [2021 1], [2022 12], W.n_period));
                    t = find(W.calds(:, 1) == 2020 & W.calds(:, 2) == 12);
                    if i_s == 4; Y_init = W.Data.Level(t, ii); else; Y_init = log(W.Data.Level(t, ii)); end
                    X.lines.data(:, i_s) = cumsum(Y(ismpl)) + Y_init;
                    X.lines.cf(:, i_s) = cumsum(Y_cf(ismpl)) + Y_init;
                end
                X.lines.series = cellstr(string(W.s_vec));
            case 'cshocks'
                W = run_script(M, 'CShocks_FxCShocks.m');
                X = pick(W, {'eta','f_eta_resid','calds'});
            case 'fig14'
                W = run_script(M, 'F1F2_VAR_Split_Sample.m');
                X = pick(W, {'G_1985m1_2020m2','G_2020m3_2024m9','G_2021m7_2024m9','irf_1985m1_2020m2', ...
                    'irf_2020m3_2024m9','irf_2021m7_2024m9','scl','f_eta_resid','n_fac'});
                X.seps_1985 = W.varout_1985m1_2020m2.seps; X.seps_2020 = W.varout_2020m3_2024m9.seps;
                X.seps_2021 = W.varout_2021m7_2024m9.seps;
            case 'andrews'
                W = run_script(M, 'lambda_eos_andrews_test.m');
                X = pick(W, {'pvalue_mat','pct_pvalue','Sdesc','n_fac'});
            case 'trend'
                W = run_script(M, 'Trend_Change_AndScatter.m');
                X = pick(W, {'Avg_growth_mat','pt_growth_mat','Sdesc','Sname','Scategory','Icode_vec','Trans_code', ...
                    'a_ip','a_pce','a_ces'});
            case 'nfac'
                W = run_script(M, 'Factor_Model_monthly_Number_of_Fators.m');
                X = pick(W, {'trace_r2','marg_r2','nfac_out'});
        end
        X = sanitize(X); %#ok<NASGU>
        save(fullfile(exportdir, [s '.mat']), '-struct', 'X', '-v7');
        msg = sprintf('%-15s ok     %7.1f s', s, toc(t0));
    catch err
        msg = sprintf('%-15s FAILED %7.1f s: %s (%s line %d)', s, toc(t0), err.message, err.stack(1).name, err.stack(1).line);
    end
    clear X W
    close all force
    fid = fopen(logf, 'a'); fprintf(fid, '  %s\n', msg); fclose(fid); disp(msg);
end
end

function W = run_script(dirpath, scriptname)
% Run one of their scripts in this function's workspace (it may call clearvars), then return that workspace.
cd(dirpath);
run(scriptname);
rs_vars__ = who;
W = struct();
for rs_k__ = 1:numel(rs_vars__)
    if ~strcmp(rs_vars__{rs_k__}, 'rs_vars__')
        W.(rs_vars__{rs_k__}) = eval(rs_vars__{rs_k__});
    end
end
end

function X = pick(W, names)
X = struct();
for k = 1:numel(names)
    if isfield(W, names{k}); X.(names{k}) = W.(names{k}); end
end
end

function v = sanitize(v)
% Strings to cellstr; structs field by field; graphics and other objects dropped.
if isstring(v)
    v = cellstr(v);
elseif isstruct(v)
    f = fieldnames(v);
    for k = 1:numel(f)
        for j = 1:numel(v)
            x = sanitize(v(j).(f{k}));
            if isempty(x) && ~(isnumeric(v(j).(f{k})) || ischar(v(j).(f{k})) || iscell(v(j).(f{k})))
                v = rmfield(v, f{k}); break
            end
            v(j).(f{k}) = x;
        end
    end
elseif iscell(v)
    v = cellfun(@sanitize, v, 'UniformOutput', false);
elseif ~(isnumeric(v) || islogical(v) || ischar(v))
    v = [];
end
end
