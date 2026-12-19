%% Digital Communications - Project Part 4, Task 1
%  BPSK with a (7,4) Hamming code over AWGN (hard-decision decoding)
%
%  Chain:  random bits -> (7,4) encoder -> BPSK mapper -> AWGN
%          -> hard-decision demapper -> syndrome decoder -> BER
%
%  Same conventions as Part 1:
%    * baseband-equivalent BPSK, 0 -> -A, 1 -> +A
%    * Eb/N0 is referenced to the energy per INFORMATION bit
%    * simulated points are overlaid on closed-form / exact theory
%
%  The encoder and decoder are written by hand (no toolbox needed).
%  If the Communications Toolbox is installed, the script also cross-checks
%  the result against MATLAB's encode / decode functions.
%
%  Requires: MATLAB R2019b+ (local functions in scripts). Toolbox optional.

clear; clc; close all;
rng('default');                       % reproducible, as in Part 1

%% 1. Parameters
n = 7;  k = 4;                        % (7,4) Hamming code
R = k/n;                              % code rate = 4/7
N_bits  = 2e6;                        % information bits per Eb/N0 point (multiple of k)
EbNo_dB = 0:1:10;                     % sweep range
EbNo    = 10.^(EbNo_dB/10);

Eb = 1;                               % energy per information bit (reference)
Ec = R*Eb;                            % energy per CODED bit  (Ec = R*Eb)

%% 2. Code definition: systematic generator and parity-check matrices
%  G = [I_k | P],   H = [P' | I_(n-k)],   codeword = [m1 m2 m3 m4 | p1 p2 p3]
P = [1 1 0;
     0 1 1;
     1 1 1;
     1 0 1];
G = [eye(k), P];                      % k x n
H = [P', eye(n-k)];                   % (n-k) x n

assert(all(all(mod(G*H', 2) == 0)), 'G*H'' must be 0 mod 2');

% Minimum distance: for a linear code it equals the minimum nonzero weight
allMsgs  = dec2bin(0:2^k-1) - '0';    % 2^k x k
allWords = mod(allMsgs*G, 2);         % 2^k x n
wt       = sum(allWords, 2);
dmin     = min(wt(wt > 0));
t        = floor((dmin-1)/2);         % guaranteed correctable errors

fprintf('(7,4) Hamming code: n = %d, k = %d, R = %.4f\n', n, k, R);
fprintf('Codeword weight distribution (weight: count):\n');
for w = unique(wt)'
    fprintf('   %d : %d\n', w, sum(wt == w));
end
fprintf('Minimum distance d_min = %d  ->  corrects t = %d error(s) per block\n\n', dmin, t);

% Syndrome lookup: syndrome (as integer 0..7) -> position of the single error
% (0 = no error). Column j of H is the syndrome produced by an error in bit j.
synWeights = (2.^(n-k-1:-1:0))';      % [4; 2; 1]
errPos = zeros(1, 2^(n-k));
for j = 1:n
    errPos(H(:, j)' * synWeights + 1) = j;
end

%% 3. Monte-Carlo simulation
msg = randi([0 1], N_bits/k, k);      % each row is one 4-bit message
cw  = mod(msg*G, 2);                  % encoder: N_bits/k codewords of 7 bits

BER_unc    = zeros(size(EbNo));       % uncoded BPSK (same data, for reference)
BER_cod    = zeros(size(EbNo));       % coded BPSK, information-bit error rate
BLER_cod   = zeros(size(EbNo));       % codeword (block) error rate
p_raw_sim  = zeros(size(EbNo));       % channel bit error rate before decoding

for i = 1:numel(EbNo)
    N0    = Eb/EbNo(i);               % same definition as Parts 1 and 2
    sigma = sqrt(N0/2);               % noise std per real dimension

    % ---- uncoded BPSK: amplitude sqrt(Eb) ----
    bits = msg(:);
    r_u  = sqrt(Eb)*(2*bits - 1) + sigma*randn(size(bits));
    BER_unc(i) = sum((r_u > 0) ~= bits) / N_bits;

    % ---- coded BPSK: amplitude sqrt(Ec) = sqrt(R*Eb) per coded bit ----
    x      = sqrt(Ec)*(2*cw - 1);                 % mapper
    r      = x + sigma*randn(size(x));            % AWGN channel
    hard   = double(r > 0);                       % hard-decision demapper
    p_raw_sim(i) = sum(hard(:) ~= cw(:)) / numel(cw);

    synd   = mod(hard*H', 2) * synWeights;        % syndrome of every block
    pos    = errPos(synd + 1)';                   % error position (0 = none)
    rows   = find(pos > 0);
    lin    = sub2ind(size(hard), rows, pos(rows));
    hard(lin) = 1 - hard(lin);                    % flip the suspected bit

    msg_hat = hard(:, 1:k);                       % systematic: info bits first
    BER_cod(i)  = sum(msg_hat(:) ~= msg(:)) / N_bits;
    BLER_cod(i) = sum(any(msg_hat ~= msg, 2)) / size(msg, 1);
end

%% 4. Theory
%  Uncoded BPSK:   Pb = 0.5*erfc(sqrt(Eb/N0))
%  Coded, hard decision: channel BER p = 0.5*erfc(sqrt(R*Eb/N0)); the decoder
%  is exact-enumerated over all 2^n error patterns (see hammingBerExact).
BER_unc_th = 0.5*erfc(sqrt(EbNo));
[BER_cod_th, BLER_cod_th, p_th] = hammingBerExact(EbNo, R, H, errPos, k, n);

%% 5. Results table
fprintf('%6s | %11s %11s | %11s %11s | %10s %10s\n', ...
    'Eb/N0', 'Unc (sim)', 'Unc (th)', 'Cod (sim)', 'Cod (th)', 'p (sim)', 'p (th)');
fprintf('%s\n', repmat('-', 1, 88));
for i = 1:numel(EbNo)
    fprintf('%4d dB | %11.3e %11.3e | %11.3e %11.3e | %10.3e %10.3e\n', ...
        EbNo_dB(i), BER_unc(i), BER_unc_th(i), BER_cod(i), BER_cod_th(i), ...
        p_raw_sim(i), p_th(i));
end
fprintf('\n');

%% 6. Crossover point and coding gain (from the exact theory, fine grid)
dBgrid = 0:0.005:14;
g      = 10.^(dBgrid/10);
bU     = 0.5*erfc(sqrt(g));
bC     = hammingBerExact(g, R, H, errPos, k, n);

iX = find(bC < bU, 1, 'first');
crossover_dB = dBgrid(iX);
fprintf('Coded BER drops below uncoded BER for Eb/N0 > %.2f dB (crossover)\n', crossover_dB);

for target = [1e-3 1e-4 1e-5 1e-6]
    reqU = interp1(log10(bU), dBgrid, log10(target));
    reqC = interp1(log10(bC), dBgrid, log10(target));
    fprintf('BER = %.0e : uncoded %.2f dB, coded %.2f dB, coding gain %+.2f dB\n', ...
        target, reqU, reqC, reqU - reqC);
end
fprintf('Asymptotic hard-decision coding gain: 10*log10(R*(t+1)) = %.2f dB\n\n', ...
    10*log10(R*(t+1)));

%% 7. Optional cross-check with MATLAB encode / decode (Communications Toolbox)
BER_tb = nan(size(EbNo));
if exist('encode', 'file') && exist('decode', 'file')
    try
        N_chk  = 4e5;                                  % shorter run is enough
        msgTb  = randi([0 1], N_chk, 1);
        codeTb = encode(msgTb, n, k, 'hamming/binary');
        for i = 1:numel(EbNo)
            sigma = sqrt((Eb/EbNo(i))/2);
            rTb   = sqrt(Ec)*(2*codeTb - 1) + sigma*randn(size(codeTb));
            msgHat = decode(double(rTb > 0), n, k, 'hamming/binary');
            BER_tb(i) = sum(msgHat(:) ~= msgTb(:)) / N_chk;
        end
        fprintf('Toolbox encode/decode cross-check completed.\n\n');
    catch ME
        warning('Toolbox cross-check skipped: %s', ME.message);
    end
else
    fprintf('encode/decode not available - toolbox cross-check skipped.\n\n');
end

%% 8. Figures
if ~exist('results', 'dir'), mkdir('results'); end

% hide zero-error points on the log axis
unc = BER_unc; unc(unc == 0) = NaN;
cod = BER_cod; cod(cod == 0) = NaN;
tb  = BER_tb;  tb(tb == 0)   = NaN;

% --- Figure 1: BER of BPSK with (7,4) Hamming vs uncoded BPSK ---
f1 = figure('Name', 'BPSK + (7,4) Hamming', 'Color', 'w');
semilogy(EbNo_dB, BER_unc_th, 'b-',  'LineWidth', 1.5); hold on;
semilogy(EbNo_dB, unc,        'bo',  'MarkerSize', 7, 'LineWidth', 1.2);
semilogy(EbNo_dB, BER_cod_th, 'r-',  'LineWidth', 1.5);
semilogy(EbNo_dB, cod,        'rs',  'MarkerSize', 7, 'LineWidth', 1.2);
legendTxt = {'Uncoded BPSK (theory)', 'Uncoded BPSK (simulation)', ...
             'BPSK + (7,4) Hamming (theory)', 'BPSK + (7,4) Hamming (simulation)'};
if any(~isnan(tb))
    semilogy(EbNo_dB, tb, 'k+', 'MarkerSize', 8, 'LineWidth', 1.2);
    legendTxt{end+1} = 'BPSK + (7,4) Hamming (MATLAB encode/decode)';
end
grid on; xlabel('E_b/N_0 (dB)'); ylabel('Bit error rate');
title('BER of BPSK with (7,4) Hamming code over AWGN (hard decision)');
legend(legendTxt, 'Location', 'southwest');
axis([min(EbNo_dB) max(EbNo_dB) 1e-6 1]);
saveas(f1, fullfile('results', 'BER_BPSK_Hamming74_vs_Uncoded.png'));

% --- Figure 2: ratio of coded to uncoded BER (theory) -> crossover ---
f2 = figure('Name', 'Coded / uncoded BER ratio', 'Color', 'w');
semilogy(dBgrid, bC ./ bU, 'm-', 'LineWidth', 1.5); hold on;
yline(1, 'k--');
xline(crossover_dB, 'g--', sprintf('crossover %.2f dB', crossover_dB), ...
    'LabelVerticalAlignment', 'bottom');
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER_{coded} / BER_{uncoded}');
title('Where does the (7,4) Hamming code start to help?');
xlim([0 14]);
saveas(f2, fullfile('results', 'BER_ratio_Hamming74_vs_Uncoded.png'));

% --- Figure 3: coded-bit error probability p vs Eb/N0 (why the code starts behind) ---
f3 = figure('Name', 'Raw channel BER', 'Color', 'w');
semilogy(EbNo_dB, BER_unc_th, 'b-', 'LineWidth', 1.5); hold on;
semilogy(EbNo_dB, p_th,       'r-', 'LineWidth', 1.5);
pr = p_raw_sim; pr(pr == 0) = NaN;
semilogy(EbNo_dB, pr, 'rs', 'MarkerSize', 7, 'LineWidth', 1.2);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('Channel bit error rate');
title('Raw channel BER: uncoded vs. coded bits (before decoding)');
legend('Uncoded bit, E_b', 'Coded bit, E_c = (4/7)E_b (theory)', ...
       'Coded bit (simulation)', 'Location', 'southwest');
axis([min(EbNo_dB) max(EbNo_dB) 1e-6 1]);
saveas(f3, fullfile('results', 'Raw_channel_BER_coded_vs_uncoded.png'));

%% ========================== Local functions ==========================
function [ber, bler, p] = hammingBerExact(EbNo, R, H, errPos, k, n)
% Exact information-BER of hard-decision single-error-correcting decoding.
% The code is linear and the BSC is symmetric, so the all-zero codeword is
% enough: enumerate all 2^n error patterns e, decode, and count the residual
% errors in the k information positions.
    p   = 0.5*erfc(sqrt(R*EbNo));                  % channel BER of a coded bit
    E   = dec2bin(0:2^n-1) - '0';                  % 2^n x n error patterns
    w   = sum(E, 2);                               % pattern weights
    syn = mod(E*H', 2) * (2.^(n-k-1:-1:0))';
    pos = errPos(syn + 1)';
    corr = zeros(size(E));
    for q = find(pos > 0)'
        corr(q, pos(q)) = 1;
    end
    resid   = mod(E + corr, 2);                    % error left after decoding
    infoErr = sum(resid(:, 1:k), 2);               % wrong information bits
    blkErr  = any(resid(:, 1:k), 2);               % block has >= 1 wrong info bit

    ber  = zeros(size(EbNo));
    bler = zeros(size(EbNo));
    for i = 1:numel(EbNo)
        prob    = p(i).^w .* (1 - p(i)).^(n - w);  % P(error pattern)
        ber(i)  = sum(prob .* infoErr) / k;
        bler(i) = sum(prob .* blkErr);
    end
end