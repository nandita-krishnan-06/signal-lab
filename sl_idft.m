function x = sl_idft(X)
%SL_IDFT  Direct O(N^2) Inverse Discrete Fourier Transform.
%   x = SL_IDFT(X) matches MATLAB's ifft(X).
    X = X(:);
    N = length(X);
    if N == 0
        x = [];
        return;
    end
    n = (0:N-1)';
    k = (0:N-1);
    W = exp(1j*2*pi/N * (n*k));
    x = (1/N) * (X.' * W);
end
