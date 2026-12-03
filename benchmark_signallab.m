function benchmark_signallab()
%BENCHMARK_SIGNALLAB  Validate every SignalLab routine against MATLAB's
%   built-in equivalents: numerical error, edge cases, and runtime.
    clc;
    fprintf('==================== SignalLab Validation Suite ====================\n\n');
    test_dft_fft();
    test_convolution();
    test_circconv();
    test_xcorr();
    test_fir();
    test_iir();
    fprintf('\n==================== All tests completed ====================\n');
end

%% ---------------- DFT / FFT ----------------
function test_dft_fft()
    fprintf('--- DFT / FFT vs fft() ---\n');
    sizes = [1 2 4 8 16 64 256 1000];   % 1000 is NOT a power of 2 (edge case)
    for N = sizes
        x = randn(1,N) + 1j*randn(1,N);
        tic; Xref = fft(x);   tref = toc;
        tic; Xdft = sl_dft(x); tdft = toc;
        tic; Xmy  = sl_fft(x); tmy  = toc;
        err_dft = max(abs(Xref - Xdft));
        err_fft = max(abs(Xref - Xmy));
        fprintf('N=%5d | DFT err=%8.2e (%.5fs) | sl_fft err=%8.2e (%.5fs) | builtin %.5fs\n', ...
            N, err_dft, tdft, err_fft, tmy, tref);
    end
    fprintf('Edge case N=0 (empty): sl_fft([]) -> %s\n', mat2str(sl_fft([])));
    fprintf('Edge case N=1: sl_fft(5) -> %s\n\n', mat2str(sl_fft(5)));
end

%% ---------------- Linear convolution ----------------
function test_convolution()
    fprintf('--- Linear Convolution vs conv() ---\n');
    cases = { ...
        [1 2 3 1], [1 1 1]; ...          % the lab's own exp2 example
        randn(1,5), randn(1,3); ...
        1,          [1 2 3]; ...         % scalar x
        [],         [1 2]; ...           % empty x (edge case)
        [1 2 3],    [] };                % empty h (edge case)
    for i = 1:size(cases,1)
        x = cases{i,1}; h = cases{i,2};
        yref = conv(x,h);
        ymy  = sl_linconv(x,h);
        if isempty(yref) && isempty(ymy)
            err = 0;
        else
            err = max(abs(yref - ymy));
        end
        fprintf('Case %d: len(x)=%d len(h)=%d -> max err=%.2e\n', i, numel(x), numel(h), err);
    end
    N = 2000; M = 50;
    x = randn(1,N); h = randn(1,M);
    tic; conv(x,h);       t1 = toc;
    tic; sl_linconv(x,h); t2 = toc;
    fprintf('Benchmark N=%d,M=%d: conv=%.5fs, sl_linconv=%.5fs (%.0fx slower)\n\n', N, M, t1, t2, t2/max(t1,eps));
end

%% ---------------- Circular convolution ----------------
function test_circconv()
    fprintf('--- Circular Convolution vs cconv() ---\n');
    % the lab's own exp3 manual-calculation example
    x = [1 2 3 1]; h = [1 2 2 1];
    yref = cconv(x,h,4);
    ymy  = sl_circconv(x,h,4);
    fprintf('N=4 lab example: err=%.2e, result=%s (expected [11 9 10 12])\n', max(abs(yref-ymy)), mat2str(ymy));

    % mismatched lengths, zero-padded internally
    x2 = [1 2 3 1 0]; h2 = [1 2 2 1 2];
    yref2 = cconv(x2,h2,5);
    ymy2  = sl_circconv(x2,h2,5);
    fprintf('N=5 mismatched-length case: err=%.2e\n', max(abs(yref2-ymy2)));

    % edge case: N smaller than either input (truncation)
    yref3 = cconv(x,h,3);
    ymy3  = sl_circconv(x,h,3);
    fprintf('N=3 truncation edge case: err=%.2e\n\n', max(abs(yref3-ymy3)));
end

%% ---------------- Cross-correlation ----------------
function test_xcorr()
    fprintf('--- Cross-Correlation vs xcorr() ---\n');
    x = [1 2 3 1 0]; h = [1 2 2 1 2];
    rref = xcorr(x,h);
    rmy  = sl_xcorr(x,h);
    fprintf('xcorr (builtin):           %s\n', mat2str(rref));
    fprintf('sl_xcorr, lag-reversed:    %s\n', mat2str(fliplr(rmy)));
    fprintf('Max diff after lag-reversal: %.2e  (0 confirms same values, reversed lag convention)\n\n', ...
        max(abs(rref - fliplr(rmy))));
end

%% ---------------- FIR filter design ----------------
function test_fir()
    fprintf('--- FIR Design (Hamming window) vs fir1() ---\n');
    N = 40; wc = 0.3;
    n = 0:N; win = 0.54 - 0.46*cos(2*pi*n/N);
    bmine = sl_firdesign(N,wc,'low',win);
    bref  = fir1(N,wc);
    fprintf('Lowpass coeff max err=%.2e\n', max(abs(bmine-bref)));

    [hmine,~] = freqz(bmine,1,512);
    [href,~]  = freqz(bref,1,512);
    fprintf('Lowpass |H(w)| max err=%.2e\n', max(abs(abs(hmine)-abs(href))));

    Nb = 40; wn = [0.3 0.6]; winb = 0.54-0.46*cos(2*pi*(0:Nb)/Nb);
    bmine_bp = sl_firdesign(Nb,wn,'bandpass',winb);
    bref_bp  = fir1(Nb,wn,'bandpass');
    fprintf('Bandpass coeff max err=%.2e\n\n', max(abs(bmine_bp-bref_bp)));
end

%% ---------------- IIR filtering ----------------
function test_iir()
    fprintf('--- IIR Filtering vs filter() ---\n');
    designs = {'cheby1 (order 4, 0.5dB, wc=0.3)', @() cheby1(4,0.5,0.3); ...
               'cheby2 (order 4, 40dB, wc=0.3)',  @() cheby2(4,40,0.3); ...
               'butter (order 4, wc=0.3)',        @() butter(4,0.3)};
    x = randn(1,300);
    for i = 1:size(designs,1)
        [b,a] = designs{i,2}();
        yref = filter(b,a,x);
        tic; filter(b,a,x);      t1 = toc;
        ymy  = sl_iirfilter(b,a,x);
        tic; sl_iirfilter(b,a,x); t2 = toc;
        fprintf('%-38s err=%.2e | builtin=%.5fs manual=%.5fs\n', designs{i,1}, max(abs(yref-ymy)), t1, t2);
    end
    fprintf('\n');
end
