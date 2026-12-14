function y = sl_circconv(x,h,N)
%SL_CIRCCONV  N-point circular convolution, matching MATLAB's cconv(x,h,N).
%   y = SL_CIRCCONV(x,h)    uses N = max(length(x),length(h))
%   y = SL_CIRCCONV(x,h,N)  zero-pads inputs shorter than N; inputs longer
%                           than N are wrapped (time-aliased) modulo N,
%                           which is what cconv does for small N.
    x = x(:).'; h = h(:).';
    if nargin < 3
        N = max(length(x),length(h));
    end
    x = padtrunc(x,N);
    h = padtrunc(h,N);
    y = zeros(1,N);
    for n = 0:N-1
        s = 0;
        for k = 0:N-1
            idx = mod(n-k,N) + 1;
            s = s + x(k+1)*h(idx);
        end
        y(n+1) = s;
    end
end

function w = padtrunc(v,N)
    % Zero-pad to N, or wrap modulo N: sample k lands in bin mod(k,N).
    w = zeros(1,N);
    for k = 1:length(v)
        idx = mod(k-1,N) + 1;
        w(idx) = w(idx) + v(k);
    end
end
