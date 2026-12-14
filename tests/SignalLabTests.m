classdef SignalLabTests < matlab.unittest.TestCase
%SIGNALLABTESTS  Automated correctness tests for every SignalLab routine,
%   validated against MATLAB's built-in equivalents. Run with:
%       results = runtests('SignalLabTests');
%       table(results)
%
%   This replaces the old printf-based script with real pass/fail
%   assertions (verifyEqual / verifyLessThan / verifyError), the way
%   MathWorks' own matlab.unittest framework is meant to be used.

    properties (Constant)
        Tol = 1e-9   % numerical tolerance for floating-point comparisons
    end

    methods (TestMethodSetup)
        function seedRandom(~)
            rng(42);   % fixed seed: every run uses the same random signals
        end
    end

    %% ---------------- DFT / FFT ----------------
    methods (Test)
        function testDftMatchesBuiltinFft(testCase)
            for N = [1 2 4 8 16 64 256]
                x = randn(1,N) + 1j*randn(1,N);
                testCase.verifyLessThan(max(abs(fft(x) - sl_dft(x))), testCase.Tol, ...
                    sprintf('sl_dft mismatch at N=%d', N));
            end
        end

        function testFftMatchesBuiltinForPowerOfTwo(testCase)
            for N = [2 8 64 256 1024]
                x = randn(1,N) + 1j*randn(1,N);
                testCase.verifyLessThan(max(abs(fft(x) - sl_fft(x))), testCase.Tol, ...
                    sprintf('sl_fft mismatch at N=%d', N));
            end
        end

        function testFftFallsBackCorrectlyForNonPowerOfTwo(testCase)
            % 1000 is deliberately not a power of 2: exercises the DFT
            % fallback path inside sl_fft, not the radix-2 recursion.
            N = 1000;
            x = randn(1,N);
            testCase.verifyLessThan(max(abs(fft(x) - sl_fft(x))), testCase.Tol);
        end

        function testIdftRecoversOriginalSignal(testCase)
            x = randn(1,32) + 1j*randn(1,32);
            X = sl_dft(x);
            xr = sl_idft(X);
            testCase.verifyLessThan(max(abs(x - xr)), testCase.Tol);
        end

        function testFftEdgeCaseEmptyInput(testCase)
            testCase.verifyEmpty(sl_fft([]));
        end

        function testFftEdgeCaseSingleSample(testCase)
            testCase.verifyEqual(sl_fft(5), 5);
        end
    end

    %% ---------------- Linear convolution ----------------
    methods (Test)
        function testLinConvMatchesBuiltinOnLabExample(testCase)
            % x(n)={1,2,3,1}, h(n)={1,1,1} from Experiment 2's manual calc
            x = [1 2 3 1]; h = [1 1 1];
            testCase.verifyEqual(sl_linconv(x,h), conv(x,h));
            testCase.verifyEqual(sl_linconv(x,h), [1 3 6 6 4 1]);
        end

        function testLinConvMatchesBuiltinRandomized(testCase)
            x = randn(1,37); h = randn(1,11);
            testCase.verifyLessThan(max(abs(conv(x,h) - sl_linconv(x,h))), testCase.Tol);
        end

        function testLinConvScalarInput(testCase)
            testCase.verifyEqual(sl_linconv(1,[1 2 3]), conv(1,[1 2 3]));
        end

        function testLinConvEmptyInputReturnsEmpty(testCase)
            testCase.verifyEmpty(sl_linconv([],[1 2]));
            testCase.verifyEmpty(sl_linconv([1 2 3],[]));
        end
    end

    %% ---------------- Circular convolution ----------------
    methods (Test)
        function testCircConvMatchesLabExample(testCase)
            % x(n)={1,2,3,1}, h(n)={1,2,2,1} from Experiment 3
            x = [1 2 3 1]; h = [1 2 2 1];
            testCase.verifyEqual(sl_circconv(x,h,4), [11 9 10 12]);
            testCase.verifyEqual(sl_circconv(x,h,4), cconv(x,h,4));
        end

        function testCircConvMismatchedLengthsZeroPadded(testCase)
            x = [1 2 3 1 0]; h = [1 2 2 1 2];
            testCase.verifyLessThan(max(abs(cconv(x,h,5) - sl_circconv(x,h,5))), testCase.Tol);
        end

        function testCircConvTruncationEdgeCase(testCase)
            % N smaller than either input length: inputs wrap modulo N
            x = [1 2 3 1]; h = [1 2 2 1];
            testCase.verifyLessThan(max(abs(cconv(x,h,3) - sl_circconv(x,h,3))), testCase.Tol);
        end
    end

    %% ---------------- Cross-correlation ----------------
    methods (Test)
        function testXcorrMatchesBuiltin(testCase)
            % sl_xcorr = conv(x, fliplr(h)) gives r(m) = sum x(n+m) h(n),
            % the same convention and lag order as xcorr(x,h).
            x = [1 2 3 1 0]; h = [1 2 2 1 2];
            [rmy, lags] = sl_xcorr(x,h);
            [rref, lref] = xcorr(x,h);
            testCase.verifyLessThan(max(abs(rref - rmy)), testCase.Tol);
            testCase.verifyEqual(lags, lref);
        end
    end

    %% ---------------- FIR design ----------------
    methods (Test)
        function testFirLowpassMatchesFir1(testCase)
            N = 40; wc = 0.3;
            n = 0:N; win = 0.54 - 0.46*cos(2*pi*n/N);
            bmine = sl_firdesign(N,wc,'low',win);
            bref  = fir1(N,wc);
            testCase.verifyLessThan(max(abs(bmine-bref)), testCase.Tol);
        end

        function testFirBandpassMatchesFir1(testCase)
            N = 40; wn = [0.3 0.6];
            n = 0:N; win = 0.54 - 0.46*cos(2*pi*n/N);
            bmine = sl_firdesign(N,wn,'bandpass',win);
            bref  = fir1(N,wn,'bandpass');
            testCase.verifyLessThan(max(abs(bmine-bref)), testCase.Tol);
        end

        function testFirFrequencyResponseMatches(testCase)
            N = 40; wc = 0.3;
            n = 0:N; win = 0.54 - 0.46*cos(2*pi*n/N);
            bmine = sl_firdesign(N,wc,'low',win);
            bref  = fir1(N,wc);
            [hmine,~] = freqz(bmine,1,512);
            [href,~]  = freqz(bref,1,512);
            testCase.verifyLessThan(max(abs(abs(hmine)-abs(href))), 1e-6);
        end
    end

    %% ---------------- IIR filtering ----------------
    methods (Test)
        function testIirFilterMatchesCheby1(testCase)
            [b,a] = cheby1(4,0.5,0.3);
            x = randn(1,300);
            testCase.verifyLessThan(max(abs(filter(b,a,x) - sl_iirfilter(b,a,x))), 1e-6);
        end

        function testIirFilterMatchesCheby2(testCase)
            [b,a] = cheby2(4,40,0.3);
            x = randn(1,300);
            testCase.verifyLessThan(max(abs(filter(b,a,x) - sl_iirfilter(b,a,x))), 1e-6);
        end

        function testIirFilterMatchesButterworth(testCase)
            [b,a] = butter(4,0.3);
            x = randn(1,300);
            testCase.verifyLessThan(max(abs(filter(b,a,x) - sl_iirfilter(b,a,x))), 1e-6);
        end
    end
end
