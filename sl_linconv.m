function y = sl_linconv(x,h)
%SL_LINCONV  Direct-sum linear convolution, matching MATLAB's conv(x,h).
%   y = SL_LINCONV(x,h). Handles empty inputs (returns []).
    x = x(:).'; h = h(:).';
    Lx = length(x); Lh = length(h);
    if Lx == 0 || Lh == 0
        y = [];
        return;
    end
    Ly = Lx + Lh - 1;
    y = zeros(1,Ly);
    for n = 1:Ly
        s = 0;
        kmin = max(1, n-Lh+1);
        kmax = min(n, Lx);
        for k = kmin:kmax
            s = s + x(k)*h(n-k+1);
        end
        y(n) = s;
    end
end
