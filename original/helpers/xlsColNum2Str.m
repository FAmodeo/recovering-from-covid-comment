function s = xlsColNum2Str(n)
% Excel column letters of column number n (1 -> 'A', 27 -> 'AA', 793 -> 'ADM'). A MATLAB internal of older releases,
% absent from R2026a and from every Stock-Watson package available; called by PCE_Data_RealQuantity_m.m:21, 23, 31, 35.
s = '';
while n > 0
    r = mod(n-1, 26);
    s = [char(65 + r) s];
    n = floor((n-1)/26);
end
end
