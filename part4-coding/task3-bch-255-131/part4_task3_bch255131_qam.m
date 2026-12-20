clear; clc; close all;
rng('default');

%% Parameters
n = 255;  k = 131;
Rc = k / n;                 % Code rate
num_blocks = 10000;         % More blocks -> lower measurable BER (~2e-7)
num_bits = num_blocks * k;  % Total information bits

EbN0_dB  = 0:0.5:14;        % Finer step to resolve the steep coded curve
EbN0_lin = 10.^(EbN0_dB/10);
M_list   = [16 4];          % 16-QAM and QPSK

BER_coded   = zeros(length(M_list), length(EbN0_dB));
BER_uncoded = zeros(length(M_list), length(EbN0_dB));

%% (a) Minimum distance of the BCH (255,131) code
try
    [kvals, tvals] = bchnumerr(n);
    t = tvals(kvals == k);
catch
    t = 18;
end
if isempty(t), t = 18; end
dmin = 2*t + 1;
fprintf('(a) BCH(255,131): t = %d, dmin = %d\n', t, dmin);

%% Generate random bits and encode
bits = randi([0 1], num_bits, 1);
bchEnc = comm.BCHEncoder(n, k);
bchDec = comm.BCHDecoder(n, k);
coded_bits = double(bchEnc(bits));

%% Simulation loop
for m = 1:length(M_list)
    M   = M_list(m);
    bps = log2(M);

    tx_coded   = qammod(coded_bits, M, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);
    tx_uncoded = qammod(bits,       M, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);

    for i = 1:length(EbN0_dB)
        EbN0 = EbN0_lin(i);

        % ----- Coded: Eb per INFORMATION bit -> Es/N0 = bps*Rc*Eb/N0 -----
        sigma_c = sqrt(1 / (2 * bps * Rc * EbN0));
        rx_c = tx_coded + sigma_c * (randn(size(tx_coded)) + 1j*randn(size(tx_coded)));
        rx_bits_c = double(qamdemod(rx_c, M, 'gray', 'OutputType', 'bit', 'UnitAveragePower', true));
        dec = double(bchDec(rx_bits_c));
        BER_coded(m, i) = sum(bits ~= dec) / num_bits;

        % ----- Uncoded -----
        sigma_u = sqrt(1 / (2 * bps * EbN0));
        rx_u = tx_uncoded + sigma_u * (randn(size(tx_uncoded)) + 1j*randn(size(tx_uncoded)));
        rx_bits_u = double(qamdemod(rx_u, M, 'gray', 'OutputType', 'bit', 'UnitAveragePower', true));
        BER_uncoded(m, i) = sum(bits ~= rx_bits_u) / num_bits;
    end
    fprintf('Finished %d-QAM simulation\n', M);
end

%% Theoretical uncoded BER
BER_th_qpsk  = qfunc(sqrt(2*EbN0_lin));
BER_th_16qam = (3/4) * qfunc(sqrt(0.8*EbN0_lin));

%% Plot BER curves
BERc = BER_coded;  BERu = BER_uncoded;
BERc(BERc == 0) = NaN;  BERu(BERu == 0) = NaN;

f = figure('Color', 'w');
semilogy(EbN0_dB, BERu(1,:), 'bo-',  'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, BERc(1,:), 'rs-',  'LineWidth', 1.5);
semilogy(EbN0_dB, BERu(2,:), 'bo--', 'LineWidth', 1.2);
semilogy(EbN0_dB, BERc(2,:), 'rs--', 'LineWidth', 1.2);
semilogy(EbN0_dB, BER_th_16qam, 'k:',  'LineWidth', 1);
semilogy(EbN0_dB, BER_th_qpsk,  'k-.', 'LineWidth', 1);
grid on;
xlabel('E_b/N_0 (dB)'); ylabel('BER');
axis([0 14 1e-7 1]);
title('16-QAM and QPSK with (255,131) BCH Code vs Uncoded');
legend('Uncoded 16-QAM (sim)', 'BCH 16-QAM', ...
       'Uncoded QPSK (sim)',   'BCH QPSK', ...
       'Theory 16-QAM', 'Theory QPSK', 'Location', 'southwest');
%% Save figure
scriptDir = fileparts(mfilename('fullpath'));
figDir = fullfile(scriptDir, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end
outFile = fullfile(figDir, 'BER_BCH_255_131_16QAM_vs_QPSK.png');
saveas(f, outFile);
% Or for sharper PPT slides (MATLAB R2020a+):
% exportgraphics(f, outFile, 'Resolution', 300);
%% (b) Coding gain at target BERs and crossover point
names   = {'16-QAM', 'QPSK'};
targets = [1e-3 1e-4];
floorBER = 1 / (2*num_bits);   % half an error: stand-in for "zero errors seen"

fprintf('\n(b) Coding gain results\n');
for m = 1:2
    for tg = targets
        [xu, ~]  = interp_ebn0(EbN0_dB, BER_uncoded(m,:), tg, floorBER);
        [xc, lb] = interp_ebn0(EbN0_dB, BER_coded(m,:),   tg, floorBER);
        if lb
            fprintf('  %s @ BER=%g: uncoded %.2f dB, coded <= %.2f dB -> gain >= %.2f dB\n', ...
                    names{m}, tg, xu, xc, xu - xc);
        else
            fprintf('  %s @ BER=%g: uncoded %.2f dB, coded %.2f dB -> gain = %.2f dB\n', ...
                    names{m}, tg, xu, xc, xu - xc);
        end
    end

    % crossover: first Eb/N0 from which coded stays better than uncoded
    worse = BER_coded(m,:) >= BER_uncoded(m,:) & BER_uncoded(m,:) > 0;
    last_worse = find(worse, 1, 'last');
    if isempty(last_worse), cross = EbN0_dB(1); else, cross = EbN0_dB(min(last_worse+1, end)); end
    fprintf('  %s: coded is better than uncoded from about Eb/N0 = %.1f dB\n', names{m}, cross);
end
fprintf('  Code rate = %.3f -> bandwidth expansion of %.2fx (n/k)\n', Rc, 1/Rc);

%% Helper: Eb/N0 (dB) needed to reach a target BER (log-interpolation)
% Zero-error points are replaced by floorBER. lowerBound = true if the first
% point at or below the target had zero errors (result is then an upper
% bound on the required Eb/N0, i.e. the true gain is at least this large).
function [x, lowerBound] = interp_ebn0(xdB, ber, target, floorBER)
    idx = find(ber <= target, 1, 'first');
    lowerBound = ~isempty(idx) && ber(idx) == 0;
    b = ber;  b(b == 0) = floorBER;
    [bs, ia] = unique(b);
    xs = xdB(ia);
    x = interp1(log10(bs), xs, log10(target), 'linear', NaN);
end
