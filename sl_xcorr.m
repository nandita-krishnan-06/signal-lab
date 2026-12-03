function [r,lags] = sl_xcorr(x,h)
%SL_XCORR  Unnormalized cross-correlation of x and h via sl_linconv.
%   [r,lags] = SL_XCORR(x,h) returns r(m) = sum_n x(n) h(n-m), for all
%   lags where the two sequences overlap, plus the matching lag vector.
%   NOTE: MATLAB's xcorr(x,h) returns the *same values in reverse lag
%   order* for real inputs (r_xcorr(m) = r_here(-m)); the test suite
%   checks this explicitly rather than assuming identical ordering.
    x = x(:).'; h = h(:).';
    Lx = length(x); Lh = length(h);
    hrev = fliplr(h);
    r = sl_linconv(x,hrev);
    lags = (-(Lh-1)):(Lx-1);
end
