function y = sl_iirfilter(b,a,x)
%SL_IIRFILTER  Direct-form I difference-equation filtering, matching
%   MATLAB's filter(b,a,x). Coefficients b,a are typically obtained from
%   a design function (butter/cheby1/cheby2/ellip) -- this implements the
%   filtering *operation* itself from the difference equation:
%     a(1)*y(n) = sum_k b(k)*x(n-k+1) - sum_k a(k)*y(n-k+1), k>=2 for a.
    x = x(:).';
    Nx = length(x);
    b = b(:).'; a = a(:).';
    b = b / a(1);
    a = a / a(1);
    nb = length(b); na = length(a);
    y = zeros(1,Nx);
    for n = 1:Nx
        s = 0;
        for k = 1:nb
            if n-k+1 >= 1
                s = s + b(k)*x(n-k+1);
            end
        end
        for k = 2:na
            if n-k+1 >= 1
                s = s - a(k)*y(n-k+1);
            end
        end
        y(n) = s;
    end
end
