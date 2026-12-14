function [r,lags] = sl_xcorr(x,h)
%SL_XCORR  Unnormalized cross-correlation of x and h via sl_linconv.
%   [r,lags] = SL_XCORR(x,h) returns the cross-correlation for all
%   lags where the two sequences overlap, plus the matching lag vector,
%   using MATLAB's convention r(m) = sum_n x(n+m) h(n). For equal-length
%   real inputs this equals xcorr(x,h) element for element.
    x = x(:).'; h = h(:).';
    Lx = length(x); Lh = length(h);
    hrev = fliplr(h);
    r = sl_linconv(x,hrev);
    lags = (-(Lh-1)):(Lx-1);
end
