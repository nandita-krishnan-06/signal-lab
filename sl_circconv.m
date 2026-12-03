function y = sl_circconv(x,h,N)
%SL_CIRCCONV  N-point circular convolution, matching MATLAB's cconv(x,h,N).
%   y = SL_CIRCCONV(x,h)    uses N = max(length(x),length(h))
%   y = SL_CIRCCONV(x,h,N)  zero-pads/truncates both inputs to length N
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

function v = padtrunc(v,N)
    L = length(v);
    if L < N
        v = [v, zeros(1,N-L)];
    else
        v = v(1:N);
    end
end
