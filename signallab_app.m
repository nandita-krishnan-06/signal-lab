function signallab_app()
%SIGNALLAB_APP  Small interactive UI for comparing SignalLab's manual
%   implementations against MATLAB's built-ins on random test signals.
    fig = uifigure('Name','SignalLab - Algorithm Comparison','Position',[100 100 680 480]);

    uilabel(fig,'Text','Algorithm:','Position',[20 440 70 22]);
    algDD = uidropdown(fig, ...
        'Items',{'FFT','Linear Convolution','Circular Convolution','Cross-Correlation'}, ...
        'Position',[90 440 190 22]);

    uilabel(fig,'Text','Signal length N:','Position',[300 440 100 22]);
    sizeField = uieditfield(fig,'numeric','Value',16,'Limits',[1 4096],'Position',[400 440 80 22]);

    runBtn = uibutton(fig,'Text','Run Comparison','Position',[500 440 150 22], ...
        'ButtonPushedFcn',@(btn,event) runComparison());

    ax = uiaxes(fig,'Position',[20 60 640 360]);
    resultLbl = uilabel(fig,'Position',[20 20 640 30],'Text','Results will appear here.');

    function runComparison()
        N = round(sizeField.Value);
        x = randn(1,N);
        h = randn(1,max(1,round(N/3)));
        alg = algDD.Value;

        switch alg
            case 'FFT'
                tic; Xref = fft(x); t1 = toc;
                tic; Xmy  = sl_fft(x); t2 = toc;
                err = max(abs(Xref-Xmy));
                plot(ax, abs(Xref), 'b-', 'LineWidth',1.5); hold(ax,'on');
                plot(ax, abs(Xmy), 'r--'); hold(ax,'off');
                legend(ax,{'fft (builtin)','sl\_fft'});
                title(ax,'Magnitude Spectrum');

            case 'Linear Convolution'
                tic; yref = conv(x,h); t1 = toc;
                tic; ymy  = sl_linconv(x,h); t2 = toc;
                err = max(abs(yref-ymy));
                plot(ax, yref, 'b-', 'LineWidth',1.5); hold(ax,'on');
                plot(ax, ymy, 'r--'); hold(ax,'off');
                legend(ax,{'conv (builtin)','sl\_linconv'});
                title(ax,'Linear Convolution');

            case 'Circular Convolution'
                Nc = max(length(x),length(h));
                tic; yref = cconv(x,h,Nc); t1 = toc;
                tic; ymy  = sl_circconv(x,h,Nc); t2 = toc;
                err = max(abs(yref-ymy));
                plot(ax, yref, 'b-', 'LineWidth',1.5); hold(ax,'on');
                plot(ax, ymy, 'r--'); hold(ax,'off');
                legend(ax,{'cconv (builtin)','sl\_circconv'});
                title(ax,sprintf('Circular Convolution, N=%d',Nc));

            case 'Cross-Correlation'
                tic; rref = xcorr(x,h); t1 = toc;
                tic; rmy  = sl_xcorr(x,h); t2 = toc;
                err = max(abs(rref - [zeros(1,numel(rref)-numel(rmy)) rmy]));
                plot(ax, rref, 'b-', 'LineWidth',1.5); hold(ax,'on');
                plot(ax, [zeros(1,numel(rref)-numel(rmy)) rmy], 'r--'); hold(ax,'off');
                legend(ax,{'xcorr (builtin)','sl\_xcorr'});
                title(ax,'Cross-Correlation');
        end
        xlabel(ax,'Sample / Lag index'); ylabel(ax,'Amplitude'); grid(ax,'on');
        resultLbl.Text = sprintf('Max error vs. builtin: %.3e   |   builtin time: %.5fs   |   manual time: %.5fs', ...
            err, t1, t2);
    end
end
