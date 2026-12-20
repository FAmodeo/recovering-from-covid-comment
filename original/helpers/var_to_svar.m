function svar = var_to_svar(varout)
% Minimal version (defined in no Stock-Watson package available). Called by F1F2_VAR_Split_Sample.m:81-83.
% Recursive (Cholesky) identification of the VAR estimated by varest.m, each shock scaled to a unit impact on
% its own variable: H = G*inv(diag(G)), G = chol(seps)'. The script multiplies the responses by diag(G) of the
% 1985m1-2020m2 VAR (:96, :201-203); the unit own impact is pinned by the published Figure 14 lines.
G = chol(varout.seps)';
svar.H = G/diag(diag(G));
svar.M = varout.coef.M;
svar.Q = varout.coef.Q;
end
