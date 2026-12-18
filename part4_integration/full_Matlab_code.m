%% Digital Communications - Project Part 4 (Tasks 1, 2 and 3 combined)
%  Task 1: BPSK + (7,4) Hamming       (encode/decode, exact theory)
%  Task 2: BPSK + (15,11) Hamming     (encode/decode)
%  Task 3: 16-QAM / QPSK + (255,131) BCH
%
%  GENERAL IDEA (same for all tasks):
%    information bits -> channel encoder (adds redundancy) -> modulator
%    -> AWGN channel -> hard-decision demodulator -> channel decoder
%    -> compare with the original bits -> BER.
%  The same bits are also sent UNCODED, so the two curves can be compared
%  at the same Eb/N0, where Eb is the energy per INFORMATION bit.
%
%  Each task is self-contained: 'clearvars' runs at the start of each one so
%  variable names (n, k, t, bits, ...) never clash. Figures stay open.
%  Local functions (hammingBerExact, interp_ebn0) are at the END of the file,
%  as MATLAB requires for scripts.
%  Requires: Communications Toolbox, MATLAB R2019b+.

clear; clc; close all;

%% ======================================================================
%%                              TASK 1
%%        BPSK with a (7,4) Hamming code (hard-decision decoding)
%% ======================================================================
clearvars -except dummy_keep_nothing   % wipe all variables from earlier work
rng('default');                        % fixed random seed -> reproducible results

%% 1. Parameters
n = 7;  k = 4;                        % (7,4) Hamming code: 4 info bits -> 7 coded bits
R = k/n;                              % code rate = 4/7
N_bits  = 2e6;                        % information bits per Eb/N0 point (multiple of k)
EbNo_dB = 0:1:10;                     % sweep range
EbNo    = 10.^(EbNo_dB/10);           % dB -> linear

Eb = 1;                               % energy per information bit (reference)
Ec = R*Eb;                            % energy per CODED bit  (Ec = R*Eb): the same
                                      % total energy is spread over more bits, so each
                                      % coded bit is weaker than an uncoded bit

%% 2. Code matrices from the toolbox (the ones encode/decode use internally)
[H, G] = hammgen(n-k);                % H: (n-k) x n parity check, G: k x n generator
assert(all(all(mod(G*H', 2) == 0)), 'G*H'' must be 0 mod 2');   % valid code check

% Positions of the information bits inside the codeword (columns of G that
% form the identity). Needed by the exact theory below, because errors that
% remain on parity positions after decoding do not count as information errors.
infoIdx = zeros(1, k);
for j = 1:k
    e = zeros(k, 1);  e(j) = 1;       % j-th unit vector
    c = find(all(G == e, 1));         % column of G equal to that unit vector
    infoIdx(j) = c(1);
end

% Minimum distance: for a linear code it equals the minimum nonzero weight.
% We list all 2^k codewords and take the smallest weight (answers part (a)).
allMsgs  = dec2bin(0:2^k-1) - '0';    % 2^k x k, every possible message
allWords = mod(allMsgs*G, 2);         % 2^k x n, every codeword
wt       = sum(allWords, 2);          % Hamming weight of each codeword
dmin     = min(wt(wt > 0));           % smallest NONZERO weight = d_min
t        = floor((dmin-1)/2);         % guaranteed correctable errors per block

fprintf('(7,4) Hamming code: n = %d, k = %d, R = %.4f\n', n, k, R);
fprintf('Information bits sit in codeword positions: %s\n', mat2str(infoIdx));
fprintf('Codeword weight distribution (weight: count):\n');
for w = unique(wt)'
    fprintf('   %d : %d\n', w, sum(wt == w));
end
fprintf('Minimum distance d_min = %d  ->  corrects t = %d error(s) per block\n\n', dmin, t);

% Syndrome lookup used by the exact theory: syndrome (integer 0..7) ->
% position of the single error (0 = no error). For a Hamming code each
% single-bit error gives a different syndrome = that column of H.
synWeights = (2.^(n-k-1:-1:0))';      % converts a binary syndrome to an integer
errPos = zeros(1, 2^(n-k));
for j = 1:n
    errPos(H(:, j)' * synWeights + 1) = j;   % column j of H -> error at bit j
end

%% 3. Monte-Carlo simulation with encode / decode
bits = randi([0 1], N_bits, 1);                       % information bits (column)
code = double(encode(bits, n, k, 'hamming/binary'));  % coded bits, N_bits/k*n

% Sanity check: toolbox encoder == bits*G (mod 2), i.e. the theory below
% really describes the same code that the simulation uses.
msgMat = reshape(bits, k, []).';
cwMat  = reshape(code, n, []).';
if isequal(cwMat, mod(msgMat*G, 2))
    fprintf('encode() output matches mod(msg*G,2) from hammgen.\n\n');
else
    warning('encode() output differs from hammgen G - theory may not match.');
end

BER_unc   = zeros(size(EbNo));        % uncoded BPSK (same data, for reference)
BER_cod   = zeros(size(EbNo));        % coded BPSK, information-bit error rate
BLER_cod  = zeros(size(EbNo));        % block error rate
p_raw_sim = zeros(size(EbNo));        % channel bit error rate before decoding
nBlocks   = N_bits/k;

for i = 1:numel(EbNo)
    N0    = Eb/EbNo(i);               % noise PSD from Eb/N0
    sigma = sqrt(N0/2);               % noise std per real dimension

    % ---- uncoded BPSK: amplitude sqrt(Eb) ----
    r_u = sqrt(Eb)*(2*bits - 1) + sigma*randn(size(bits));   % 0->-A, 1->+A, add noise
    BER_unc(i) = sum((r_u > 0) ~= bits) / N_bits;            % threshold at 0, count errors

    % ---- coded BPSK: amplitude sqrt(Ec) = sqrt(R*Eb) per coded bit ----
    x    = sqrt(Ec)*(2*code - 1);                 % mapper
    r    = x + sigma*randn(size(x));              % AWGN channel
    hard = double(r > 0);                         % hard-decision demapper
    p_raw_sim(i) = sum(hard ~= code) / numel(code);   % raw BER before decoding

    msg_hat = double(decode(hard, n, k, 'hamming/binary'));   % toolbox decoder
    err     = (msg_hat ~= bits);                              % info-bit errors
    BER_cod(i)  = sum(err) / N_bits;
    BLER_cod(i) = sum(any(reshape(err, k, []), 1)) / nBlocks; % blocks with >=1 error
end

%% 4. Theory
%  Uncoded BPSK:   Pb = 0.5*erfc(sqrt(Eb/N0))
%  Coded, hard decision: channel BER p = 0.5*erfc(sqrt(R*Eb/N0)); the decoder
%  is exact-enumerated over all 2^n error patterns (see hammingBerExact).
BER_unc_th = 0.5*erfc(sqrt(EbNo));
[BER_cod_th, BLER_cod_th, p_th] = hammingBerExact(EbNo, R, H, errPos, infoIdx, k, n);

%% 5. Results table (simulation vs theory side by side)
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
% Crossover = Eb/N0 above which the coded system beats the uncoded one
% (below it, the weaker coded bits cost more than the code corrects).
dBgrid = 0:0.005:14;                  % fine grid for accurate interpolation
g      = 10.^(dBgrid/10);
bU     = 0.5*erfc(sqrt(g));           % uncoded theory
bC     = hammingBerExact(g, R, H, errPos, infoIdx, k, n);   % coded theory

iX = find(bC < bU, 1, 'first');       % first point where coded is better
crossover_dB = dBgrid(iX);
fprintf('Coded BER drops below uncoded BER for Eb/N0 > %.2f dB (crossover)\n', crossover_dB);

% Coding gain = Eb/N0 saved at a given BER (uncoded requirement - coded requirement)
for target = [1e-3 1e-4 1e-5 1e-6]
    reqU = interp1(log10(bU), dBgrid, log10(target));
    reqC = interp1(log10(bC), dBgrid, log10(target));
    fprintf('BER = %.0e : uncoded %.2f dB, coded %.2f dB, coding gain %+.2f dB\n', ...
        target, reqU, reqC, reqU - reqC);
end
fprintf('Asymptotic hard-decision coding gain: 10*log10(R*(t+1)) = %.2f dB\n\n', ...
    10*log10(R*(t+1)));

%% 7. Figures
if ~exist('results', 'dir'), mkdir('results'); end   % folder for saved plots

% hide zero-error points on the log axis (log(0) cannot be plotted)
unc = BER_unc; unc(unc == 0) = NaN;
cod = BER_cod; cod(cod == 0) = NaN;

% --- Figure 1: BER of BPSK with (7,4) Hamming vs uncoded BPSK ---
% Lines = theory, markers = simulation.
f1 = figure('Name', 'BPSK + (7,4) Hamming', 'Color', 'w');
semilogy(EbNo_dB, BER_unc_th, 'b-',  'LineWidth', 1.5); hold on;
semilogy(EbNo_dB, unc,        'bo',  'MarkerSize', 7, 'LineWidth', 1.2);
semilogy(EbNo_dB, BER_cod_th, 'r-',  'LineWidth', 1.5);
semilogy(EbNo_dB, cod,        'rs',  'MarkerSize', 7, 'LineWidth', 1.2);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('Bit error rate');
title('BER of BPSK with (7,4) Hamming code over AWGN (hard decision)');
legend('Uncoded BPSK (theory)', 'Uncoded BPSK (simulation)', ...
       'BPSK + (7,4) Hamming (theory)', ...
       'BPSK + (7,4) Hamming (simulation, MATLAB encode/decode)', ...
       'Location', 'southwest');
axis([min(EbNo_dB) max(EbNo_dB) 1e-6 1]);
saveas(f1, fullfile('results', 'BER_BPSK_Hamming74_vs_Uncoded.png'));

% --- Figure 2: ratio of coded to uncoded BER (theory) -> crossover ---
% Ratio < 1 means the code helps; the dashed lines mark ratio = 1 and the crossover.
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
% Coded bits have less energy (Ec = 4/7 Eb), so their raw error rate is worse
% than an uncoded bit's; the decoder must first make up for that loss.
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


%% ======================================================================
%%                              TASK 2
%%        BPSK with a (15,11) Hamming code (hard-decision decoding)
%% ======================================================================
clearvars -except dummy_keep_nothing
rng('default');

%% Parameters
n = 15;
k = 11;
Rc = k / n;                 % Code rate (11/15 ~ 0.733: less redundancy than (7,4))
num_blocks = 1e5;           % Number of blocks
num_bits = num_blocks * k;  % Total information bits

EbN0_dB = 0:1:9;
BER_coded   = zeros(1, length(EbN0_dB));
BER_uncoded = zeros(1, length(EbN0_dB));

%% Generate random bits
bits = randi([0 1], num_bits, 1);

%% Hamming (15,11) encoding
% Every group of 11 bits becomes a 15-bit codeword (4 parity bits added).
coded_bits = encode(bits, n, k, 'hamming/binary');

%% BPSK modulation (0 -> -1, 1 -> +1)
% Unit amplitude is used for both streams; the energy difference between
% coded and uncoded is applied through the noise level below instead.
tx_coded   = 2 * coded_bits - 1;
tx_uncoded = 2 * bits - 1;

%% Simulation loop
for i = 1:length(EbN0_dB)
    EbN0 = 10^(EbN0_dB(i) / 10);

    % ----- Coded BPSK (Eb is per information bit) -----
    % Eb/N0 refers to information bits, so each coded bit has Ec = Rc*Eb,
    % which is equivalent to a noise variance of 1/(2*Rc*Eb/N0) at unit amplitude.
    sigma_coded = sqrt(1 / (2 * Rc * EbN0));
    rx_coded = tx_coded + sigma_coded * randn(size(tx_coded));   % AWGN channel

    rx_bits_coded = double(rx_coded >= 0);              % Hard decision
    decoded_bits  = decode(rx_bits_coded, n, k, 'hamming/binary');  % corrects 1 error/block
    BER_coded(i)  = sum(bits ~= decoded_bits) / num_bits;

    % ----- Uncoded BPSK -----
    sigma_uncoded = sqrt(1 / (2 * EbN0));               % no rate loss: Ec = Eb
    rx_uncoded = tx_uncoded + sigma_uncoded * randn(size(tx_uncoded));

    rx_bits_uncoded = double(rx_uncoded >= 0);
    BER_uncoded(i)  = sum(bits ~= rx_bits_uncoded) / num_bits;
end

%% Plot BER curves
figure;
semilogy(EbN0_dB, BER_uncoded, 'b-o', 'LineWidth', 1.5);
hold on;
semilogy(EbN0_dB, BER_coded, 'r-s', 'LineWidth', 1.5);
grid on;
xlabel('E_b/N_0 (dB)');
ylabel('BER');
title('BPSK with (15,11) Hamming Code vs Uncoded BPSK');
legend('Uncoded BPSK', 'Hamming (15,11) Coded BPSK', 'Location', 'southwest');

% Vertical line at the crossover point (value 4 dB read off the plot by eye)
xline(4, '--k', 'Coding is better for E_b/N_0 > 4 dB', ...
      'LineWidth', 1.3, ...
      'LabelVerticalAlignment', 'bottom', ...
      'LabelHorizontalAlignment', 'right', ...
      'HandleVisibility', 'off');   % keeps it out of the legend


%% ======================================================================
%%                              TASK 3
%%     16-QAM and QPSK with a (255,131) BCH code vs uncoded
%% ======================================================================
clearvars -except dummy_keep_nothing
rng('default');

%% Parameters
n = 255;  k = 131;
Rc = k / n;                 % Code rate (~0.514: about half the bits are redundancy)
num_blocks = 10000;         % More blocks -> lower measurable BER (~2e-7)
num_bits = num_blocks * k;  % Total information bits

EbN0_dB  = 0:0.5:14;        % Finer step to resolve the steep coded curve
EbN0_lin = 10.^(EbN0_dB/10);
M_list   = [16 4];          % 16-QAM and QPSK (4-QAM = QPSK)

BER_coded   = zeros(length(M_list), length(EbN0_dB));   % row 1: 16-QAM, row 2: QPSK
BER_uncoded = zeros(length(M_list), length(EbN0_dB));

%% (a) Minimum distance of the BCH (255,131) code
% bchnumerr lists the (k, t) pairs available for length n; t is the number of
% errors the code can correct. For a BCH code the designed distance is
% dmin >= 2t+1. If the lookup fails, t = 18 is the known value for (255,131).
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
bchEnc = comm.BCHEncoder(n, k);       % system objects for the BCH encoder/decoder
bchDec = comm.BCHDecoder(n, k);
coded_bits = double(bchEnc(bits));    % each 131 info bits -> 255 coded bits

%% Simulation loop
for m = 1:length(M_list)
    M   = M_list(m);
    bps = log2(M);                    % bits per symbol (4 for 16-QAM, 2 for QPSK)

    % Gray-mapped QAM with unit average symbol power (Es = 1)
    tx_coded   = qammod(coded_bits, M, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);
    tx_uncoded = qammod(bits,       M, 'gray', 'InputType', 'bit', 'UnitAveragePower', true);

    for i = 1:length(EbN0_dB)
        EbN0 = EbN0_lin(i);

        % ----- Coded: Eb per INFORMATION bit -> Es/N0 = bps*Rc*Eb/N0 -----
        % With Es = 1, N0 = 1/(Es/N0); noise std per real dimension = sqrt(N0/2).
        sigma_c = sqrt(1 / (2 * bps * Rc * EbN0));
        rx_c = tx_coded + sigma_c * (randn(size(tx_coded)) + 1j*randn(size(tx_coded)));  % complex AWGN
        rx_bits_c = double(qamdemod(rx_c, M, 'gray', 'OutputType', 'bit', 'UnitAveragePower', true));  % hard bits
        dec = double(bchDec(rx_bits_c));                  % BCH decoder corrects up to t errors/block
        BER_coded(m, i) = sum(bits ~= dec) / num_bits;

        % ----- Uncoded -----
        sigma_u = sqrt(1 / (2 * bps * EbN0));             % no code rate factor
        rx_u = tx_uncoded + sigma_u * (randn(size(tx_uncoded)) + 1j*randn(size(tx_uncoded)));
        rx_bits_u = double(qamdemod(rx_u, M, 'gray', 'OutputType', 'bit', 'UnitAveragePower', true));
        BER_uncoded(m, i) = sum(bits ~= rx_bits_u) / num_bits;
    end
    fprintf('Finished %d-QAM simulation\n', M);
end

%% Theoretical uncoded BER (approximations for Gray-coded QAM over AWGN)
BER_th_qpsk  = qfunc(sqrt(2*EbN0_lin));                 % QPSK = BPSK per axis
BER_th_16qam = (3/4) * qfunc(sqrt(0.8*EbN0_lin));       % standard 16-QAM approximation

%% Plot BER curves
BERc = BER_coded;  BERu = BER_uncoded;
BERc(BERc == 0) = NaN;  BERu(BERu == 0) = NaN;          % zero-error points can't be shown on log axis

figure;
semilogy(EbN0_dB, BERu(1,:), 'bo-',  'LineWidth', 1.5); hold on;   % blue = uncoded, red = coded
semilogy(EbN0_dB, BERc(1,:), 'rs-',  'LineWidth', 1.5);            % solid = 16-QAM
semilogy(EbN0_dB, BERu(2,:), 'bo--', 'LineWidth', 1.2);            % dashed = QPSK
semilogy(EbN0_dB, BERc(2,:), 'rs--', 'LineWidth', 1.2);
semilogy(EbN0_dB, BER_th_16qam, 'k:',  'LineWidth', 1);            % black = theory
semilogy(EbN0_dB, BER_th_qpsk,  'k-.', 'LineWidth', 1);
grid on;
xlabel('E_b/N_0 (dB)'); ylabel('BER');
axis([0 14 1e-7 1]);
title('16-QAM and QPSK with (255,131) BCH Code vs Uncoded');
legend('Uncoded 16-QAM (sim)', 'BCH 16-QAM', ...
       'Uncoded QPSK (sim)',   'BCH QPSK', ...
       'Theory 16-QAM', 'Theory QPSK', 'Location', 'southwest');

%% (b) Coding gain at target BERs and crossover point
names   = {'16-QAM', 'QPSK'};
targets = [1e-3 1e-4];
floorBER = 1 / (2*num_bits);   % half an error: stand-in for "zero errors seen"

fprintf('\n(b) Coding gain results\n');
for m = 1:2
    for tg = targets
        % Eb/N0 needed by each system to reach the target BER
        [xu, ~]  = interp_ebn0(EbN0_dB, BER_uncoded(m,:), tg, floorBER);
        [xc, lb] = interp_ebn0(EbN0_dB, BER_coded(m,:),   tg, floorBER);
        % gain = uncoded requirement - coded requirement (in dB).
        % If the coded curve hit zero errors, the gain is only a lower bound.
        if lb
            fprintf('  %s @ BER=%g: uncoded %.2f dB, coded <= %.2f dB -> gain >= %.2f dB\n', ...
                    names{m}, tg, xu, xc, xu - xc);
        else
            fprintf('  %s @ BER=%g: uncoded %.2f dB, coded %.2f dB -> gain = %.2f dB\n', ...
                    names{m}, tg, xu, xc, xu - xc);
        end
    end

    % crossover: first Eb/N0 from which coded stays better than uncoded
    worse = BER_coded(m,:) >= BER_uncoded(m,:) & BER_uncoded(m,:) > 0;   % points where coded is NOT better
    last_worse = find(worse, 1, 'last');                                  % last such point
    if isempty(last_worse), cross = EbN0_dB(1); else, cross = EbN0_dB(min(last_worse+1, end)); end
    fprintf('  %s: coded is better than uncoded from about Eb/N0 = %.1f dB\n', names{m}, cross);
end
% The price of coding: n/k times more transmitted bits -> n/k times more bandwidth
% (or more transmit time) for the same information rate.
fprintf('  Code rate = %.3f -> bandwidth expansion of %.2fx (n/k)\n', Rc, 1/Rc);


%% ========================== Local functions ==========================
% (must stay at the end of the script file)

% ---- Task 1 ----
function [ber, bler, p] = hammingBerExact(EbNo, R, H, errPos, infoIdx, k, n)
% Exact information-BER of hard-decision single-error-correcting decoding.
% The code is linear and the BSC is symmetric, so the all-zero codeword is
% enough: enumerate all 2^n error patterns e, decode, and count the residual
% errors in the k information positions (infoIdx).
    p   = 0.5*erfc(sqrt(R*EbNo));                  % channel BER of a coded bit
    E   = dec2bin(0:2^n-1) - '0';                  % 2^n x n error patterns
    w   = sum(E, 2);                               % pattern weights
    syn = mod(E*H', 2) * (2.^(n-k-1:-1:0))';       % syndrome of each pattern (as integer)
    pos = errPos(syn + 1)';                        % bit the decoder would flip (0 = none)
    corr = zeros(size(E));                         % the decoder's correction pattern
    for q = find(pos > 0)'
        corr(q, pos(q)) = 1;
    end
    resid   = mod(E + corr, 2);                    % error left after decoding
    infoErr = sum(resid(:, infoIdx), 2);           % wrong information bits
    blkErr  = any(resid(:, infoIdx), 2);           % block has >= 1 wrong info bit

    ber  = zeros(size(EbNo));
    bler = zeros(size(EbNo));
    for i = 1:numel(EbNo)
        prob    = p(i).^w .* (1 - p(i)).^(n - w);  % P(error pattern)
        ber(i)  = sum(prob .* infoErr) / k;        % average wrong info bits per bit
        bler(i) = sum(prob .* blkErr);             % probability the block is wrong
    end
end

% ---- Task 3 ----
% Eb/N0 (dB) needed to reach a target BER (log-interpolation).
% Zero-error points are replaced by floorBER. lowerBound = true if the first
% point at or below the target had zero errors (result is then an upper
% bound on the required Eb/N0, i.e. the true gain is at least this large).
function [x, lowerBound] = interp_ebn0(xdB, ber, target, floorBER)
    idx = find(ber <= target, 1, 'first');
    lowerBound = ~isempty(idx) && ber(idx) == 0;
    b = ber;  b(b == 0) = floorBER;                % avoid log10(0)
    [bs, ia] = unique(b);                          % interp1 needs unique, sorted x values
    xs = xdB(ia);
    x = interp1(log10(bs), xs, log10(target), 'linear', NaN);
end
