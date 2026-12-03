function X = sl_fft(x)
%SL_FFT  Recursive radix-2 Cooley-Tukey FFT.
%   X = SL_FFT(x) matches MATLAB's fft(x) in value (not necessarily in
%   speed). If length(x) is not a power of 2, falls back to the direct
%   O(N^2) DFT (sl_dft) so the function always returns a correct result.
    x = x(:).';
    N = length(x);
    if N == 0
        X = [];
        return;
    end
    if N == 1
        X = x;
        return;
    end
    if mod(log2(N),1) == 0
        X = radix2(x);
    else
        X = sl_dft(x);
    end
end

function X = radix2(x)
    N = length(x);
    if N == 1
        X = x;
        return;
    end
    Xeven = radix2(x(1:2:end));
    Xodd  = radix2(x(2:2:end));
    k = 0:(N/2-1);
    twiddle = exp(-1j*2*pi*k/N);
    t = twiddle .* Xodd;
    X = [Xeven + t, Xeven - t];
end
