% RUN_TESTS  Run the SignalLab unit test suite and print a pass/fail table.
addpath('tests');
results = runtests('SignalLabTests');
disp(table(results));
fprintf('\n%d/%d tests passed.\n', sum([results.Passed]), numel(results));
