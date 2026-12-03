function X = sl_dft(x)
%SL_DFT  Direct O(N^2) Discrete Fourier Transform (matrix form).
%   X = SL_DFT(x) returns the DFT of vector x, matching MATLAB's fft(x)
%   for the same input. Implemented directly from the definition
%   X(k) = sum_n x(n) * exp(-j*2*pi*k*n/N), as a single matrix multiply.
    x = x(:);
    N = length(x);
    if N == 0
        X = [];
        return;
    end
    n = (0:N-1)';
    k = (0:N-1);
    W = exp(-1j*2*pi/N * (n*k));   % N x N DFT matrix, W(n+1,k+1)
    X = (x.' * W);                  % row vector output
end
