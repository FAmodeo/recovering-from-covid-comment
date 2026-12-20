function irf = var_irf(svar, n_irf)
% Minimal version (defined in no Stock-Watson package available). Called by F1F2_VAR_Split_Sample.m:81-83.
% irf(i,j,h): response of variable i to structural shock j at horizon h-1, h = 1..n_irf, from the companion
% form of varest.m: y(t) = Q*z(t), z(t) = M*z(t-1) + [H; 0]*e(t).
ns = size(svar.Q,1);
Z = zeros(size(svar.M,1),ns);
Z(1:ns,:) = svar.H;
irf = NaN(ns,ns,n_irf);
for h = 1:n_irf
    irf(:,:,h) = svar.Q*Z;
    Z = svar.M*Z;
end
end
