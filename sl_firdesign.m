function b = sl_firdesign(N,wc,type,window)
%SL_FIRDESIGN  Windowed-sinc FIR filter design, matching MATLAB's fir1
%   (including fir1's default passband-gain normalisation).
%   b = SL_FIRDESIGN(N,wc,type,window)
%     N      : filter order (length = N+1), N must be even for 'high'/'stop'
%     wc     : normalized cutoff (0,1), or [wc1 wc2] for bandpass/stop
%     type   : 'low' | 'high' | 'bandpass' | 'stop'
%     window : length-(N+1) window vector (default: Hamming)
    n = 0:N;
    if nargin < 4
        window = 0.54 - 0.46*cos(2*pi*n/N);
    end
    M = N/2;
    m = n - M;

    switch type
        case 'low'
            hd = wc(1) * sincfn(wc(1)*m);
        case 'high'
            hd = sincfn(m) - wc(1)*sincfn(wc(1)*m);
        case 'bandpass'
            w1 = wc(1); w2 = wc(2);
            hd = w2*sincfn(w2*m) - w1*sincfn(w1*m);
        case 'stop'
            w1 = wc(1); w2 = wc(2);
            hd = sincfn(m) - (w2*sincfn(w2*m) - w1*sincfn(w1*m));
        otherwise
            error('sl_firdesign:badtype','Unknown filter type "%s"',type);
    end
    b = hd .* window;

    % Scale exactly like fir1's default ('scale'): unit gain at the centre
    % of the first passband (DC for low/stop, Nyquist for high, the band
    % centre for bandpass).
    switch type
        case {'low','stop'}, f0 = 0;
        case 'high',         f0 = 1;
        case 'bandpass',     f0 = (wc(1)+wc(2))/2;
    end
    b = b / abs(sum(b .* exp(-1j*pi*f0*n)));
end

function y = sincfn(t)
    y = ones(size(t));
    nz = t ~= 0;
    y(nz) = sin(pi*t(nz)) ./ (pi*t(nz));
end
