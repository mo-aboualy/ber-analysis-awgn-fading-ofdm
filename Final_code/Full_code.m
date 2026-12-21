function all_project_parts()
% Runs all four parts of the project in order.
clc; close all;

run_part1_awgn();
run_part2_rayleigh();
part3_ofdm_ebn0_smooth();
run_part4_channel_coding();
end


%% ======================================================================
%  PART 1: Single-carrier system over AWGN
%  ======================================================================
function run_part1_awgn()
%% 0. Environment Initialization
rng('default'); % Ensure reproducibility of Monte Carlo simulation results


%% ========================================================================
%  1. SIMULATION PARAMETERS & INITIALIZATION
%  ========================================================================

% Number of transmitted bits (chosen as a multiple of 12 to be evenly
% divisible by log2(M) = 1, 2, 3, and 4 bits/symbol without padding)
numBits             = 1.2e6;

% Signal-to-Noise Ratio (Eb/No) parameters
EbNo_dB             = -2 : 1 : 14;
EbNo_lin            = 10 .^ (EbNo_dB / 10);
numSNR              = length(EbNo_dB);

% Generate uniformly distributed random binary data stream
txBits              = randi([0, 1], 1, numBits);

% Pre-allocate memory for simulated BER vectors
BER_sim_BPSK        = zeros(1, numSNR);
BER_sim_QPSK_Gray   = zeros(1, numSNR);
BER_sim_QPSK_NoGray = zeros(1, numSNR);
BER_sim_8PSK        = zeros(1, numSNR);
BER_sim_16QAM       = zeros(1, numSNR);
BER_sim_BFSK        = zeros(1, numSNR);


%% ========================================================================
%  2. BASEBAND MAPPER (TRANSMITTER)
%  ========================================================================

% -------------------------------------------------------------------------
% 2.1 BPSK Mapper (Figure 2)
%     Mapping : '0' -> -1, '1' -> +1
%     Energy  : Es = Eb = 1
% -------------------------------------------------------------------------
txSym_BPSK          = 2 * txBits - 1;

% -------------------------------------------------------------------------
% 2.2 QPSK Mapper - Gray Coded (Figure 2: b0 b1)
%     Mapping : 00 -> -1-1j | 01 -> -1+1j | 11 -> +1+1j | 10 -> +1-1j
%     Energy  : Es = 2  =>  Eb = Es / 2 = 1
% -------------------------------------------------------------------------
bits_QPSK           = reshape(txBits, 2, []).';          % [N/2 x 2] matrix
I_QPSK_Gray         = 2 * bits_QPSK(:, 1) - 1;           % In-phase (b0)
Q_QPSK_Gray         = 2 * bits_QPSK(:, 2) - 1;           % Quadrature (b1)
txSym_QPSK_Gray     = I_QPSK_Gray + 1j * Q_QPSK_Gray;

% -------------------------------------------------------------------------
% 2.3 QPSK Mapper - Non-Gray Coded (Figure 3: b0 b1)
%     Mapping : 00 -> -1-1j | 01 -> -1+1j | 10 -> +1+1j | 11 -> +1-1j
%     Logic   : I-component is determined by b0
%               Q-component is determined by (b0 XOR b1)
%     Energy  : Es = 2  =>  Eb = Es / 2 = 1
% -------------------------------------------------------------------------
I_QPSK_NoGray       = 2 * bits_QPSK(:, 1) - 1;
Q_QPSK_NoGray       = 2 * xor(bits_QPSK(:, 1), bits_QPSK(:, 2)) - 1;
txSym_QPSK_NoGray   = I_QPSK_NoGray + 1j * Q_QPSK_NoGray;

% -------------------------------------------------------------------------
% 2.4 8PSK Mapper - Gray Coded (Figure 2: b0 b1 b2)
%     Mapping : Unit-circle phases indexed by decimal value of [b0 b1 b2]
%               000 (0) ->   0     | 001 (1) ->  pi/4
%               010 (2) -> 3*pi/4  | 011 (3) ->  pi/2
%               100 (4) -> -pi/4   | 101 (5) -> -pi/2
%               110 (6) ->  pi     | 111 (7) -> -3*pi/4
%     Energy  : Es = 1  =>  Eb = Es / 3 = 1/3
% -------------------------------------------------------------------------
phaseAngles_8PSK    = [0, pi/4, 3*pi/4, pi/2, -pi/4, -pi/2, pi, -3*pi/4];
constellation_8PSK  = exp(1j * phaseAngles_8PSK).';      % [8 x 1] LUT

bits_8PSK           = reshape(txBits, 3, []).';          % [N/3 x 3] matrix
symIdx_8PSK         = bits_8PSK(:, 1) * 4 + ...
                      bits_8PSK(:, 2) * 2 + ...
                      bits_8PSK(:, 3) + 1;               % 1-based index
txSym_8PSK          = constellation_8PSK(symIdx_8PSK);

% -------------------------------------------------------------------------
% 2.5 16-QAM Mapper - Gray Coded (Figure 2: b0 b1 b2 b3)
%     Mapping : I-axis (b0 b1) & Q-axis (b2 b3)
%               00 -> -3 | 01 -> -1 | 11 -> +1 | 10 -> +3
%     Energy  : Es = 10  =>  Eb = Es / 4 = 2.5
% -------------------------------------------------------------------------
bits_16QAM          = reshape(txBits, 4, []).';          % [N/4 x 4] matrix
I_16QAM             = (2 * bits_16QAM(:, 1) - 1) .* (3 - 2 * bits_16QAM(:, 2));
Q_16QAM             = (2 * bits_16QAM(:, 3) - 1) .* (3 - 2 * bits_16QAM(:, 4));
txSym_16QAM         = I_16QAM + 1j * Q_16QAM;

% -------------------------------------------------------------------------
% 2.6 BFSK Mapper - Orthogonal Signal-Space Representation (Task 1.5)
%     Basis   : phi_1(t) = sqrt(2/Tb)*cos(2*pi*f1*t)
%               phi_2(t) = sqrt(2/Tb)*cos(2*pi*f2*t)
%     Mapping : Bit '0' (s1) -> [sqrt(Eb), 0]  (1 + 0j)
%               Bit '1' (s2) -> [0, sqrt(Eb)]  (0 + 1j)
%     Energy  : Es = Eb = 1
% -------------------------------------------------------------------------
Eb_BFSK             = 1.0;
phi1_BFSK           = (txBits == 0) * sqrt(Eb_BFSK);     % Projection on phi_1
phi2_BFSK           = (txBits == 1) * sqrt(Eb_BFSK);     % Projection on phi_2
txSym_BFSK          = phi1_BFSK + 1j * phi2_BFSK;


%% ========================================================================
%  3. AWGN CHANNEL & MAXIMUM LIKELIHOOD DEMAPPER LOOP
%  ========================================================================

fprintf('==============================================================================\n');
fprintf('  Starting Baseband Monte Carlo BER Simulation (%d bits)\n', numBits);
fprintf('==============================================================================\n');

for idx = 1 : numSNR

    current_EbNo = EbNo_lin(idx);

    % ---------------------------------------------------------------------
    % 3.1 BPSK Channel & Demapper (Eb = 1)
    % ---------------------------------------------------------------------
    Eb_BPSK             = 1.0;
    No_BPSK             = Eb_BPSK / current_EbNo;
    noise_BPSK          = sqrt(No_BPSK / 2) * randn(size(txSym_BPSK));

    rxSym_BPSK          = txSym_BPSK + noise_BPSK;
    rxBits_BPSK         = (rxSym_BPSK > 0);

    BER_sim_BPSK(idx)   = sum(rxBits_BPSK ~= txBits) / numBits;

    % ---------------------------------------------------------------------
    % 3.2 QPSK Channel & Demapper - Gray & Non-Gray (Eb = 1)
    % ---------------------------------------------------------------------
    Eb_QPSK             = 1.0;
    No_QPSK             = Eb_QPSK / current_EbNo;
    noise_QPSK          = sqrt(No_QPSK / 2) * ...
                          (randn(size(txSym_QPSK_Gray)) + 1j * randn(size(txSym_QPSK_Gray)));

    % --- Case A: Figure 2 (Gray-Coded QPSK) ---
    rxSym_QPSK_Gray     = txSym_QPSK_Gray + noise_QPSK;
    det_b0_Gray         = real(rxSym_QPSK_Gray) > 0;
    det_b1_Gray         = imag(rxSym_QPSK_Gray) > 0;
    rxBits_QPSK_Gray    = reshape([det_b0_Gray, det_b1_Gray].', 1, []);

    BER_sim_QPSK_Gray(idx) = sum(rxBits_QPSK_Gray ~= txBits) / numBits;

    % --- Case B: Figure 3 (Non-Gray-Coded QPSK) ---
    rxSym_QPSK_NoGray   = txSym_QPSK_NoGray + noise_QPSK;
    det_I_NoGray        = real(rxSym_QPSK_NoGray) > 0;
    det_Q_NoGray        = imag(rxSym_QPSK_NoGray) > 0;

    det_b0_NoGray       = det_I_NoGray;
    det_b1_NoGray       = xor(det_I_NoGray, det_Q_NoGray);
    rxBits_QPSK_NoGray  = reshape([det_b0_NoGray, det_b1_NoGray].', 1, []);

    BER_sim_QPSK_NoGray(idx) = sum(rxBits_QPSK_NoGray ~= txBits) / numBits;

    % ---------------------------------------------------------------------
    % 3.3 8PSK Channel & Minimum-Distance Demapper (Eb = 1/3)
    % ---------------------------------------------------------------------
    Eb_8PSK             = 1 / 3;
    No_8PSK             = Eb_8PSK / current_EbNo;
    noise_8PSK          = sqrt(No_8PSK / 2) * ...
                          (randn(size(txSym_8PSK)) + 1j * randn(size(txSym_8PSK)));

    rxSym_8PSK          = txSym_8PSK + noise_8PSK;

    % Compute squared Euclidean distance to all 8 reference constellation points
    euclideanDistSq     = abs(rxSym_8PSK - constellation_8PSK.').^2;
    [~, minDistIdx]     = min(euclideanDistSq, [], 2);
    decVal_8PSK         = minDistIdx - 1;                % Convert to [0..7]

    % Recover binary triplet [b0, b1, b2] from decimal symbol index
    det_b0_8PSK         = floor(decVal_8PSK / 4);
    det_b1_8PSK         = floor(mod(decVal_8PSK, 4) / 2);
    det_b2_8PSK         = mod(decVal_8PSK, 2);
    rxBits_8PSK         = reshape([det_b0_8PSK, det_b1_8PSK, det_b2_8PSK].', 1, []);

    BER_sim_8PSK(idx)   = sum(rxBits_8PSK ~= txBits) / numBits;

    % ---------------------------------------------------------------------
    % 3.4 16-QAM Channel & Decision-Boundary Demapper (Eb = 2.5)
    % ---------------------------------------------------------------------
    Eb_16QAM            = 2.5;
    No_16QAM            = Eb_16QAM / current_EbNo;
    noise_16QAM         = sqrt(No_16QAM / 2) * ...
                          (randn(size(txSym_16QAM)) + 1j * randn(size(txSym_16QAM)));

    rxSym_16QAM         = txSym_16QAM + noise_16QAM;
    rx_I                = real(rxSym_16QAM);
    rx_Q                = imag(rxSym_16QAM);

    % Optimal ML decision boundaries for {-3, -1, +1, +3} are at 0 and +/-2
    det_b0_16QAM        = (rx_I >= 0);
    det_b1_16QAM        = (abs(rx_I) < 2);
    det_b2_16QAM        = (rx_Q >= 0);
    det_b3_16QAM        = (abs(rx_Q) < 2);

    rxBits_16QAM        = reshape([det_b0_16QAM, det_b1_16QAM, ...
                                   det_b2_16QAM, det_b3_16QAM].', 1, []);

    BER_sim_16QAM(idx)  = sum(rxBits_16QAM ~= txBits) / numBits;

    % ---------------------------------------------------------------------
    % 3.5 BFSK Channel & Correlator Decision Demapper (Task 1.5, Eb = 1)
    % ---------------------------------------------------------------------
    No_BFSK             = Eb_BFSK / current_EbNo;
    noise_BFSK          = sqrt(No_BFSK / 2) * ...
                          (randn(size(txSym_BFSK)) + 1j * randn(size(txSym_BFSK)));

    rxSym_BFSK          = txSym_BFSK + noise_BFSK;

    % Optimal ML decision rule: compare projection on phi_2 vs. phi_1
    r1_BFSK             = real(rxSym_BFSK);
    r2_BFSK             = imag(rxSym_BFSK);
    rxBits_BFSK         = (r2_BFSK > r1_BFSK);

    BER_sim_BFSK(idx)   = sum(rxBits_BFSK ~= txBits) / numBits;

end


%% ========================================================================
%  4. THEORETICAL BER EXPRESSIONS
%  ========================================================================
%  Note: Using Q(x) = 0.5 * erfc(x / sqrt(2))

% 4.1 BPSK Exact Theoretical BER
BER_theo_BPSK           = 0.5 * erfc(sqrt(EbNo_lin));

% 4.2 QPSK (Gray Coded - Fig 2) Exact Theoretical BER
BER_theo_QPSK_Gray      = 0.5 * erfc(sqrt(EbNo_lin));

% 4.3 QPSK (Non-Gray Coded - Fig 3) Exact Theoretical BER
%     Horizontal symbol errors cause 2 bit errors; vertical cause 1 bit error
p_branch                = 0.5 * erfc(sqrt(EbNo_lin));
BER_theo_QPSK_NoGray    = 1.5 * p_branch - (p_branch .^ 2);

% 4.4 8PSK (Gray Coded) Tight Upper Bound Approximation
BER_theo_8PSK           = (1 / 3) * erfc(sqrt(3 * EbNo_lin) * sin(pi / 8));

% 4.5 16-QAM (Gray Coded) Tight Theoretical Approximation
BER_theo_16QAM          = (3 / 8) * erfc(sqrt((2 / 5) * EbNo_lin));

% 4.6 BFSK (Coherent Orthogonal) Exact Theoretical BER (Task 1.5)
BER_theo_BFSK           = 0.5 * erfc(sqrt(EbNo_lin / 2));


%% ========================================================================
%  5. TASK 1.5: BFSK BASEBAND EQUIVALENT WAVEFORM & PSD SIMULATION
%  ========================================================================
%  Passband Signal:
%    s_i(t) = sqrt(2*Eb/Tb) * cos(2*pi*f_i*t),  0 <= t <= Tb
%    f_i    = (n_c + i) / Tb,  i = 1, 2   =>  df = f_2 - f_1 = 1 / Tb
%
%  Baseband Equivalent Models:
%    Model A (Reference Carrier fc = f1 = (nc + 1)/Tb):
%      s_bb1(t) = sqrt(2*Eb/Tb)
%      s_bb2(t) = sqrt(2*Eb/Tb) * exp(j * 2*pi * t / Tb)
%
%    Model B (Symmetric Center Carrier fc = (f1 + f2)/2 = (nc + 1.5)/Tb):
%      s_bb1(t) = sqrt(2*Eb/Tb) * exp(-j * pi * t / Tb)
%      s_bb2(t) = sqrt(2*Eb/Tb) * exp(+j * pi * t / Tb)
%  ========================================================================

fprintf('Simulating Task 1.5 Baseband Equivalent BFSK Waveform & PSD...\n');

% Time & Sampling Parameters for Waveform Generation
Tb                      = 1.0;                      % Normalized bit period (1 s)
Fs                      = 64 / Tb;                  % Sampling frequency (64 samples/bit)
Ts                      = 1 / Fs;                   % Sampling interval
numBits_PSD             = 20000;                    % Number of bits for Welch PSD
t_bit                   = 0 : Ts : (Tb - Ts);       % Single-bit time vector [1 x 64]

% Extract bit subset and define complex envelope amplitude
bits_PSD                = txBits(1 : numBits_PSD).';
A_env                   = sqrt(2 * Eb_BFSK / Tb);

% --- 5.1 Model A Waveform: Carrier fc = f1 ---
s_bb1_ModelA            = A_env * ones(1, length(t_bit));
s_bb2_ModelA            = A_env * exp(1j * 2 * pi * (1 / Tb) * t_bit);

matWave_ModelA          = (bits_PSD == 0) * s_bb1_ModelA + ...
                          (bits_PSD == 1) * s_bb2_ModelA;
txWave_BFSK_ModelA      = reshape(matWave_ModelA.', 1, []);

% --- 5.2 Model B Waveform: Symmetric Carrier fc = (f1 + f2) / 2 ---
s_bb1_ModelB            = A_env * exp(-1j * pi * (1 / Tb) * t_bit);
s_bb2_ModelB            = A_env * exp(+1j * pi * (1 / Tb) * t_bit);

matWave_ModelB          = (bits_PSD == 0) * s_bb1_ModelB + ...
                          (bits_PSD == 1) * s_bb2_ModelB;
txWave_BFSK_ModelB      = reshape(matWave_ModelB.', 1, []);

% --- 5.3 Estimate Baseband PSD via Welch's Method ---
windowLen               = 2048;
nOverlap                = windowLen / 2;
nFFT                    = 4096;

[psd_ModelA, f_vec]     = pwelch(txWave_BFSK_ModelA, hamming(windowLen), ...
                                 nOverlap, nFFT, Fs, 'centered');
[psd_ModelB, ~]         = pwelch(txWave_BFSK_ModelB, hamming(windowLen), ...
                                 nOverlap, nFFT, Fs, 'centered');

% Normalized frequency vector (f * Tb)
f_norm                  = f_vec * Tb;


%% ========================================================================
%  6. DISPLAY SUMMARY TABLE IN COMMAND WINDOW
%  ========================================================================

fprintf('\n-------------------------------------------------------------------------------------\n');
fprintf(' Eb/No (dB) |    BPSK    | QPSK (Fig2)| QPSK (Fig3)|   16-QAM   |    8PSK    |    BFSK    \n');
fprintf('-------------------------------------------------------------------------------------\n');
for idx = 1 : numSNR
    fprintf('   %5.1f    |  %.3e |  %.3e |  %.3e |  %.3e |  %.3e |  %.3e \n', ...
        EbNo_dB(idx), BER_sim_BPSK(idx), BER_sim_QPSK_Gray(idx), ...
        BER_sim_QPSK_NoGray(idx), BER_sim_16QAM(idx), BER_sim_8PSK(idx), BER_sim_BFSK(idx));
end
fprintf('-------------------------------------------------------------------------------------\n\n');


%% ========================================================================
%  7. PLOTTING & VISUALIZATION (TASKS 1.4 & 1.5)
%  ========================================================================

% Common plot styling parameters
axisFontSize            = 11;
titleFontSize           = 12;
lineWidthTheo           = 1.8;
lineWidthSim            = 1.4;
markerSizeSim           = 7;
yAxisLimits             = [1e-6, 1];
xAxisLimits             = [EbNo_dB(1), EbNo_dB(end)];

% -------------------------------------------------------------------------
% Figure 1: BPSK Performance (Task 1.4)
% -------------------------------------------------------------------------
figure('Name', 'Fig 1: BPSK BER Performance', 'NumberTitle', 'off', 'Color', 'w');
semilogy(EbNo_dB, BER_theo_BPSK, 'b-',  'LineWidth', lineWidthTheo); hold on;
semilogy(EbNo_dB, BER_sim_BPSK,  'ro',  'LineWidth', lineWidthSim, 'MarkerSize', markerSizeSim);
grid on; box on;
xlim(xAxisLimits); ylim(yAxisLimits);
set(gca, 'FontSize', axisFontSize);
xlabel('$E_b/N_0\ \mathrm{(dB)}$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
ylabel('Bit Error Rate (BER)', 'Interpreter', 'latex', 'FontSize', titleFontSize);
title('BER vs. $E_b/N_0$ Performance for BPSK Modulation', 'Interpreter', 'latex', 'FontSize', titleFontSize);
legend({'Theoretical BPSK', 'Simulated BPSK'}, 'Location', 'southwest', 'FontSize', 10);

% -------------------------------------------------------------------------
% Figure 2: QPSK (Figure 2 - Gray Coded) Performance (Task 1.4)
% -------------------------------------------------------------------------
figure('Name', 'Fig 2: QPSK (Gray) BER Performance', 'NumberTitle', 'off', 'Color', 'w');
semilogy(EbNo_dB, BER_theo_QPSK_Gray, 'r-', 'LineWidth', lineWidthTheo); hold on;
semilogy(EbNo_dB, BER_sim_QPSK_Gray,  'ks', 'LineWidth', lineWidthSim, 'MarkerSize', markerSizeSim);
grid on; box on;
xlim(xAxisLimits); ylim(yAxisLimits);
set(gca, 'FontSize', axisFontSize);
xlabel('$E_b/N_0\ \mathrm{(dB)}$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
ylabel('Bit Error Rate (BER)', 'Interpreter', 'latex', 'FontSize', titleFontSize);
title('BER vs. $E_b/N_0$ Performance for Gray-Coded QPSK (Figure 2)', 'Interpreter', 'latex', 'FontSize', titleFontSize);
legend({'Theoretical QPSK (Gray)', 'Simulated QPSK (Gray)'}, 'Location', 'southwest', 'FontSize', 10);

% -------------------------------------------------------------------------
% Figure 3: 8PSK (Gray Coded) Performance (Task 1.4)
% -------------------------------------------------------------------------
figure('Name', 'Fig 3: 8PSK BER Performance', 'NumberTitle', 'off', 'Color', 'w');
semilogy(EbNo_dB, BER_theo_8PSK, 'm-', 'LineWidth', lineWidthTheo); hold on;
semilogy(EbNo_dB, BER_sim_8PSK,  'kd', 'LineWidth', lineWidthSim, 'MarkerSize', markerSizeSim);
grid on; box on;
xlim(xAxisLimits); ylim(yAxisLimits);
set(gca, 'FontSize', axisFontSize);
xlabel('$E_b/N_0\ \mathrm{(dB)}$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
ylabel('Bit Error Rate (BER)', 'Interpreter', 'latex', 'FontSize', titleFontSize);
title('BER vs. $E_b/N_0$ Performance for Gray-Coded 8PSK', 'Interpreter', 'latex', 'FontSize', titleFontSize);
legend({'Theoretical 8PSK (Tight Bound)', 'Simulated 8PSK'}, 'Location', 'southwest', 'FontSize', 10);

% -------------------------------------------------------------------------
% Figure 4: 16-QAM (Gray Coded) Performance (Task 1.4)
% -------------------------------------------------------------------------
figure('Name', 'Fig 4: 16-QAM BER Performance', 'NumberTitle', 'off', 'Color', 'w');
semilogy(EbNo_dB, BER_theo_16QAM, 'g-', 'LineWidth', lineWidthTheo); hold on;
semilogy(EbNo_dB, BER_sim_16QAM,  'k^', 'LineWidth', lineWidthSim, 'MarkerSize', markerSizeSim);
grid on; box on;
xlim(xAxisLimits); ylim(yAxisLimits);
set(gca, 'FontSize', axisFontSize);
xlabel('$E_b/N_0\ \mathrm{(dB)}$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
ylabel('Bit Error Rate (BER)', 'Interpreter', 'latex', 'FontSize', titleFontSize);
title('BER vs. $E_b/N_0$ Performance for Gray-Coded 16-QAM', 'Interpreter', 'latex', 'FontSize', titleFontSize);
legend({'Theoretical 16-QAM', 'Simulated 16-QAM'}, 'Location', 'southwest', 'FontSize', 10);

% -------------------------------------------------------------------------
% Figure 5: Combined Comparison of All 4 Modulation Schemes (Task 1.4)
% -------------------------------------------------------------------------
figure('Name', 'Fig 5: All Modulation Schemes Combined', 'NumberTitle', 'off', 'Color', 'w');
semilogy(EbNo_dB, BER_theo_BPSK,      'b-',  'LineWidth', lineWidthTheo); hold on;
semilogy(EbNo_dB, BER_sim_BPSK,       'bo',  'LineWidth', lineWidthSim, 'MarkerSize', 6);
semilogy(EbNo_dB, BER_theo_QPSK_Gray, 'r--', 'LineWidth', lineWidthTheo);
semilogy(EbNo_dB, BER_sim_QPSK_Gray,  'rx',  'LineWidth', lineWidthSim, 'MarkerSize', 8);
semilogy(EbNo_dB, BER_theo_16QAM,     'g-',  'LineWidth', lineWidthTheo);
semilogy(EbNo_dB, BER_sim_16QAM,      'gs',  'LineWidth', lineWidthSim, 'MarkerSize', 6);
semilogy(EbNo_dB, BER_theo_8PSK,      'm-',  'LineWidth', lineWidthTheo);
semilogy(EbNo_dB, BER_sim_8PSK,       'md',  'LineWidth', lineWidthSim, 'MarkerSize', 6);
grid on; box on;
xlim(xAxisLimits); ylim([1e-5, 1]);
set(gca, 'FontSize', axisFontSize);
xlabel('$E_b/N_0\ \mathrm{(dB)}$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
ylabel('Bit Error Rate (BER)', 'Interpreter', 'latex', 'FontSize', titleFontSize);
title('BER Performance Comparison: BPSK, QPSK, 16-QAM, and 8PSK', 'Interpreter', 'latex', 'FontSize', titleFontSize);
legend({'BPSK (Theoretical)',   'BPSK (Simulated)', ...
        'QPSK (Theoretical)',   'QPSK (Simulated)', ...
        '16-QAM (Theoretical)', '16-QAM (Simulated)', ...
        '8PSK (Theoretical)',   '8PSK (Simulated)'}, ...
       'Location', 'southwest', 'FontSize', 9);

% -------------------------------------------------------------------------
% Figure 6: QPSK Comparison - Figure 2 (Gray) vs. Figure 3 (Non-Gray) (Task 1.4)
% -------------------------------------------------------------------------
figure('Name', 'Fig 6: QPSK Gray vs Non-Gray', 'NumberTitle', 'off', 'Color', 'w');
semilogy(EbNo_dB, BER_theo_QPSK_Gray,   'b-',  'LineWidth', lineWidthTheo); hold on;
semilogy(EbNo_dB, BER_sim_QPSK_Gray,    'bo',  'LineWidth', lineWidthSim, 'MarkerSize', markerSizeSim);
semilogy(EbNo_dB, BER_theo_QPSK_NoGray, 'r--', 'LineWidth', lineWidthTheo);
semilogy(EbNo_dB, BER_sim_QPSK_NoGray,  'rs',  'LineWidth', lineWidthSim, 'MarkerSize', markerSizeSim);
grid on; box on;
xlim(xAxisLimits); ylim([1e-5, 1]);
set(gca, 'FontSize', axisFontSize);
xlabel('$E_b/N_0\ \mathrm{(dB)}$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
ylabel('Bit Error Rate (BER)', 'Interpreter', 'latex', 'FontSize', titleFontSize);
title('Effect of Bit Mapping on QPSK: Gray (Fig. 2) vs. Non-Gray (Fig. 3)', 'Interpreter', 'latex', 'FontSize', titleFontSize);
legend({'QPSK Fig. 2 (Gray) - Theoretical',     'QPSK Fig. 2 (Gray) - Simulated', ...
        'QPSK Fig. 3 (Non-Gray) - Theoretical', 'QPSK Fig. 3 (Non-Gray) - Simulated'}, ...
       'Location', 'southwest', 'FontSize', 9.5);

% -------------------------------------------------------------------------
% Figure 7: BFSK BER vs. Eb/No Performance (Task 1.5)
% -------------------------------------------------------------------------
figure('Name', 'Fig 7: BFSK BER Performance (Task 1.5)', 'NumberTitle', 'off', 'Color', 'w');
semilogy(EbNo_dB, BER_theo_BFSK, 'b-',  'LineWidth', lineWidthTheo); hold on;
semilogy(EbNo_dB, BER_sim_BFSK,  'ro',  'LineWidth', lineWidthSim, 'MarkerSize', markerSizeSim);
semilogy(EbNo_dB, BER_theo_BPSK, 'k--', 'LineWidth', 1.4);
grid on; box on;
xlim(xAxisLimits); ylim(yAxisLimits);
set(gca, 'FontSize', axisFontSize);
xlabel('$E_b/N_0\ \mathrm{(dB)}$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
ylabel('Bit Error Rate (BER)', 'Interpreter', 'latex', 'FontSize', titleFontSize);
title('BER vs. $E_b/N_0$ Performance for Coherent Orthogonal BFSK', 'Interpreter', 'latex', 'FontSize', titleFontSize);
legend({'Theoretical BFSK', 'Simulated BFSK', 'Theoretical BPSK (3 dB Reference)'}, ...
       'Location', 'southwest', 'FontSize', 10);

% -------------------------------------------------------------------------
% Figure 8: BFSK Baseband Equivalent PSD - Carrier fc = f1 (Task 1.5)
% -------------------------------------------------------------------------
figure('Name', 'Fig 8: BFSK Baseband PSD (fc = f1)', 'NumberTitle', 'off', 'Color', 'w');
plot(f_norm, 10 * log10(psd_ModelA / max(psd_ModelA)), 'b-', 'LineWidth', 1.5);
grid on; box on;
xlim([-4, 4]); ylim([-50, 5]);
set(gca, 'FontSize', axisFontSize);
xlabel('Normalized Frequency $(f - f_1)T_b$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
ylabel('Normalized PSD $\mathrm{(dB)}$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
title('Simulated Baseband PSD of BFSK ($f_c = f_1$, Tones at $0$ and $1/T_b$)', ...
      'Interpreter', 'latex', 'FontSize', titleFontSize);
legend({'Simulated Baseband PSD ($f_c = f_1$)'}, 'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 10);

% -------------------------------------------------------------------------
% Figure 9: BFSK Baseband Equivalent PSD - Symmetric Carrier fc = (f1+f2)/2 (Task 1.5)
% -------------------------------------------------------------------------
figure('Name', 'Fig 9: BFSK Baseband PSD (Symmetric fc)', 'NumberTitle', 'off', 'Color', 'w');
plot(f_norm, 10 * log10(psd_ModelB / max(psd_ModelB)), 'r-', 'LineWidth', 1.5);
grid on; box on;
xlim([-4, 4]); ylim([-50, 5]);
set(gca, 'FontSize', axisFontSize);
xlabel('Normalized Frequency $(f - f_c)T_b$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
ylabel('Normalized PSD $\mathrm{(dB)}$', 'Interpreter', 'latex', 'FontSize', titleFontSize);
title('Simulated Baseband PSD of BFSK ($f_c = \frac{f_1+f_2}{2}$, Tones at $\pm \frac{1}{2T_b}$)', ...
      'Interpreter', 'latex', 'FontSize', titleFontSize);
legend({'Simulated Baseband PSD ($f_c = (f_1+f_2)/2$)'}, 'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 10);
end


%% ======================================================================
%  PART 2: Rayleigh flat-fading channel
%  ======================================================================
function run_part2_rayleigh()
%% Digital Communications Project Part 2
%  BER Performance for BPSK, QPSK, and 16-QAM over Rayleigh Flat Fading Channel

% Common Simulation Parameters
N_bits = 1e6;                   % Total number of bits (divisible by 4 for 16-QAM)
SNR_dB = 0:2:30;                % SNR (Eb/No) range in dB
SNR_linear = 10.^(SNR_dB/10);   % Linear SNR values

% Step (a): Generate random binary bit stream bk in {0, 1}
b_k = randi([0, 1], 1, N_bits);

%% ========================================================================
%  PART 1: BPSK Simulation
%  ========================================================================
Eb_BPSK = 1;
BER_BPSK = zeros(size(SNR_dB));

% Step (b): BPSK Modulation (0 -> -1, 1 -> +1)
x_BPSK = (2 * b_k - 1) * sqrt(Eb_BPSK);

for i = 1:length(SNR_dB)
    No = Eb_BPSK / SNR_linear(i);

    % Steps (c, d, e): Pass through Rayleigh channel and apply channel inversion
    y_eq = pass_through_rayleigh_channel(x_BPSK, No);

    % Step (e): Hard Decision Decoding (Threshold = 0)
    b_hat_BPSK = real(y_eq) > 0;

    % Step (f): Compute BPSK BER
    BER_BPSK(i) = sum(b_k ~= b_hat_BPSK) / N_bits;
end

% Theoretical BER for BPSK/QPSK over AWGN Channel
BER_AWGN_BPSK_QPSK = 0.5 * erfc(sqrt(SNR_linear));

% Figure 1: BPSK over Rayleigh Channel Only
figure;
semilogy(SNR_dB, BER_BPSK, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 6);
grid on; xlabel('SNR (E_b/N_0) [dB]'); ylabel('Bit Error Rate (BER)');
title('BER Performance of BPSK over Rayleigh Flat Fading Channel');
ylim([1e-5 1]); legend('BPSK Rayleigh (Simulation)');

% Figure 2: BPSK Comparison (Rayleigh vs. AWGN)
figure;
semilogy(SNR_dB, BER_BPSK, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_AWGN_BPSK_QPSK, 'r--s', 'LineWidth', 1.5, 'MarkerSize', 6);
grid on; xlabel('SNR (E_b/N_0) [dB]'); ylabel('Bit Error Rate (BER)');
title('BPSK BER Comparison: Rayleigh Flat Fading vs. AWGN Channel');
ylim([1e-5 1]); legend('BPSK over Rayleigh Channel', 'BPSK over AWGN Channel');

%% ========================================================================
%  PART 2: QPSK Simulation
%  ========================================================================
Eb_QPSK = 1;                    % Es = 1^2 + 1^2 = 2 -> Eb = Es/2 = 1
BER_QPSK = zeros(size(SNR_dB));

% Step (b): QPSK Modulation (b0 -> I, b1 -> Q)
b_0_qpsk = b_k(1:2:end);
b_1_qpsk = b_k(2:2:end);
x_QPSK = (2 * b_0_qpsk - 1) + 1j * (2 * b_1_qpsk - 1);

for i = 1:length(SNR_dB)
    No = Eb_QPSK / SNR_linear(i);

    % Steps (c, d, e): Pass through Rayleigh channel and apply channel inversion
    y_eq = pass_through_rayleigh_channel(x_QPSK, No);

    % Step (e): Hard Decision Decoding on I and Q (Threshold = 0)
    b_hat_QPSK = zeros(1, N_bits);
    b_hat_QPSK(1:2:end) = real(y_eq) > 0;
    b_hat_QPSK(2:2:end) = imag(y_eq) > 0;

    % Step (f): Compute QPSK BER
    BER_QPSK(i) = sum(b_k ~= b_hat_QPSK) / N_bits;
end

% Figure 3: QPSK over Rayleigh Channel Only
figure;
semilogy(SNR_dB, BER_QPSK, 'm-d', 'LineWidth', 1.5, 'MarkerSize', 6);
grid on; xlabel('SNR (E_b/N_0) [dB]'); ylabel('Bit Error Rate (BER)');
title('BER Performance of QPSK over Rayleigh Flat Fading Channel');
ylim([1e-5 1]); legend('QPSK Rayleigh (Simulation)');

% Figure 4: QPSK Comparison (Rayleigh vs. AWGN)
figure;
semilogy(SNR_dB, BER_QPSK, 'm-d', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_AWGN_BPSK_QPSK, 'r--s', 'LineWidth', 1.5, 'MarkerSize', 6);
grid on; xlabel('SNR (E_b/N_0) [dB]'); ylabel('Bit Error Rate (BER)');
title('QPSK BER Comparison: Rayleigh Flat Fading vs. AWGN Channel');
ylim([1e-5 1]); legend('QPSK over Rayleigh Channel', 'QPSK over AWGN Channel');

%% ========================================================================
%  PART 3: 16-QAM Simulation
%  ========================================================================
Eb_16QAM = 2.5;                 % Es = 10 -> Eb = Es/4 = 2.5
BER_16QAM = zeros(size(SNR_dB));

% Extract 4 bits per symbol (b0, b1, b2, b3)
b_0 = b_k(1:4:end);
b_1 = b_k(2:4:end);
b_2 = b_k(3:4:end);
b_3 = b_k(4:4:end);

% Step (b): 16-QAM Gray Mapping based on given constellation
% 00 -> -3, 01 -> -1, 11 -> +1, 10 -> +3
I_16QAM = (2 * b_0 - 1) .* (3 - 2 * b_1);
Q_16QAM = (2 * b_2 - 1) .* (3 - 2 * b_3);
x_16QAM = I_16QAM + 1j * Q_16QAM;

for i = 1:length(SNR_dB)
    No = Eb_16QAM / SNR_linear(i);

    % Steps (c, d, e): Pass through Rayleigh channel and apply channel inversion
    y_eq = pass_through_rayleigh_channel(x_16QAM, No);

    % Step (e): Hard Decision Decoding for 16-QAM (Thresholds at 0 and +/-2)
    I_rx = real(y_eq);
    Q_rx = imag(y_eq);

    b0_hat = I_rx > 0;          % Sign of I determines b0
    b1_hat = abs(I_rx) < 2;     % Magnitude of I (<2 means +/-1, >2 means +/-3)
    b2_hat = Q_rx > 0;          % Sign of Q determines b2
    b3_hat = abs(Q_rx) < 2;     % Magnitude of Q (<2 means +/-1, >2 means +/-3)

    % Reconstruct estimated bit stream
    b_hat_16QAM = zeros(1, N_bits);
    b_hat_16QAM(1:4:end) = b0_hat;
    b_hat_16QAM(2:4:end) = b1_hat;
    b_hat_16QAM(3:4:end) = b2_hat;
    b_hat_16QAM(4:4:end) = b3_hat;

    % Step (f): Compute 16-QAM BER
    BER_16QAM(i) = sum(b_k ~= b_hat_16QAM) / N_bits;
end

% Theoretical BER for 16-QAM over AWGN Channel
BER_AWGN_16QAM = (3/8) * erfc(sqrt((2/5) * SNR_linear));

% Figure 5: 16-QAM over Rayleigh Channel Only
figure;
semilogy(SNR_dB, BER_16QAM, 'g-^', 'LineWidth', 1.5, 'MarkerSize', 6);
grid on; xlabel('SNR (E_b/N_0) [dB]'); ylabel('Bit Error Rate (BER)');
title('BER Performance of 16-QAM over Rayleigh Flat Fading Channel');
ylim([1e-5 1]); legend('16-QAM Rayleigh (Simulation)');

% Figure 6: 16-QAM Comparison (Rayleigh vs. AWGN)
figure;
semilogy(SNR_dB, BER_16QAM, 'g-^', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_AWGN_16QAM, 'r--s', 'LineWidth', 1.5, 'MarkerSize', 6);
grid on; xlabel('SNR (E_b/N_0) [dB]'); ylabel('Bit Error Rate (BER)');
title('16-QAM BER Comparison: Rayleigh Flat Fading vs. AWGN Channel');
ylim([1e-5 1]); legend('16-QAM over Rayleigh Channel', '16-QAM over AWGN Channel');

%% ========================================================================
%  Overall Comparison Figure: BPSK vs. QPSK vs. 16-QAM over Rayleigh
%  ========================================================================
figure;
semilogy(SNR_dB, BER_BPSK, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(SNR_dB, BER_QPSK, 'm--d', 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(SNR_dB, BER_16QAM, 'g-^', 'LineWidth', 1.5, 'MarkerSize', 6);
grid on; xlabel('SNR (E_b/N_0) [dB]'); ylabel('Bit Error Rate (BER)');
title('BER Comparison: BPSK, QPSK, and 16-QAM over Rayleigh Channel');
ylim([1e-5 1]);
legend('BPSK', 'QPSK', '16-QAM');

%% ========================================================================
%  Helper Function: Rayleigh Channel, AWGN, and Channel Inversion
%  ========================================================================
end

function y_eq = pass_through_rayleigh_channel(x_k, No)
    N_sym = length(x_k);

    % Step (c): Generate Rayleigh fading channel (Mean = 0, Var = 1/2)
    h_k = sqrt(1/2) * (randn(1, N_sym) + 1j * randn(1, N_sym));

    % Step (c): Generate AWGN noise (Mean = 0, Var = No/2)
    n_k = sqrt(No/2) * (randn(1, N_sym) + 1j * randn(1, N_sym));

    % Step (d): Compute received symbol vector yk = hk * xk + nk
    y_k = h_k .* x_k + n_k;

    % Step (e): Channel Inversion (compensate for channel gain)
    y_eq = y_k ./ h_k;
end


%% ======================================================================
%  PART 3: 256-point OFDM system
%  ======================================================================
function results = part3_ofdm_ebn0_smooth()


rng(42, 'twister');
tStart = tic;

figDir = fullfile(pwd, 'OFDM_figures_EbN0_smooth');
if ~exist(figDir, 'dir')
    mkdir(figDir);
end

%% 1. Simulation parameters
Nfft             = 256;            % IFFT/FFT size
cpLen            = 16;             % CP length in samples
ebn0Db           = 0:2:30;         % simulated Eb/N0 range [dB]
diagnosticEbN0dB = 12;             % Eb/N0 for the diagnostic snapshots
countPaddingInEb = true;

% --- Monte Carlo control (increase maxOFDMSymbols for even smoother tails) ---
blockSyms           = 200;         % OFDM symbols per vectorised call (multiple of evmFrameSyms)
evmFrameSyms        = 8;           % EVM is averaged per 8-symbol frame
minErrors           = 100;         % target number of bit errors per point
minOFDMSymbols      = 800;         % minimum symbols per point (= 100 frames of 8)
flatSymbolsPerGamma = 30;          % flat fading: minimum symbols = this * (Eb/N0 linear)
maxOFDMSymbols      = 100000;      % cap per point
minValidErrors      = 20;          % a point is drawn only if it has >= this many errors

assert(mod(blockSyms, evmFrameSyms) == 0, 'blockSyms must be a multiple of evmFrameSyms.');
assert(cpLen >= 0 && cpLen < Nfft, 'cpLen must be between 0 and Nfft-1.');

MList        = [2 16];
modNames     = {'BPSK', '16-QAM'};
channelNames = {'Flat Rayleigh fading', ...
                'Frequency-selective Rayleigh fading'};
codingNames  = {'No coding', 'Rate-1/5 repetition'};

% Block interleaver [rows cols]; rows*cols must equal Nfft*log2(M).
interleaverSizes = [16 16; 32 32];
assert(all(interleaverSizes(:,1) .* interleaverSizes(:,2) == Nfft * log2(MList(:))), ...
    'Interleaver size must equal the number of bits per OFDM symbol.');

nMod  = numel(MList);
nChan = numel(channelNames);
nCode = numel(codingNames);
nSNR  = numel(ebn0Db);

% Result arrays are indexed as (modulation, channel, coding, Eb/N0).
BER         = zeros(nMod, nChan, nCode, nSNR);
EVM         = zeros(nMod, nChan, nCode, nSNR);
errorCounts = zeros(size(BER));
bitCounts   = zeros(size(BER));
symCounts   = zeros(size(BER));

% Es/N0 - Eb/N0 offset applied for each (modulation, coding).
esn0OffsetDb = zeros(nMod, nCode);
for im = 1:nMod
    for ic = 1:nCode
        nInfo = infoBitsPerOFDMSymbol(MList(im), ic == 2, Nfft);
        if countPaddingInEb
            esn0OffsetDb(im, ic) = 10*log10(nInfo / Nfft);
        else
            esn0OffsetDb(im, ic) = 10*log10(log2(MList(im)) * codeRateOf(ic == 2));
        end
    end
end
fprintf('\nEs/N0 (dB) = Eb/N0 (dB) + offset\n');
for im = 1:nMod
    for ic = 1:nCode
        fprintf('  %-7s | %-22s | offset = %+6.2f dB\n', ...
            modNames{im}, codingNames{ic}, esn0OffsetDb(im, ic));
    end
end

%% 2. Monte Carlo simulation (adaptive length per point)
for im = 1:nMod
    M         = MList(im);
    interRows = interleaverSizes(im, 1);
    interCols = interleaverSizes(im, 2);

    fprintf('\n=== %s ===\n', modNames{im});

    for ich = 1:nChan
        for ic = 1:nCode
            useCoding = (ic == 2);
            fprintf('%s | %s\n', channelNames{ich}, codingNames{ic});
            needErrors = true;       % false after a point shows zero errors at the cap

            for isnr = 1:nSNR
                gammaB = 10^(ebn0Db(isnr)/10);

                minSym = minOFDMSymbols;
                if needErrors && ich == 1          % flat fading: average many deep fades
                    minSym = max(minSym, ceil(flatSymbolsPerGamma * gammaB));
                end
                minSym = min(minSym, maxOFDMSymbols);

                totalErrors = 0;  totalBits = 0;
                evmSum = 0;       evmFrames = 0;
                nSym = 0;

                while nSym < maxOFDMSymbols
                    [nErr, nBits, evmS, evmN] = simulateBlock( ...
                        M, useCoding, ich, Nfft, cpLen, blockSyms, gammaB, ...
                        countPaddingInEb, interRows, interCols, evmFrameSyms, false);

                    totalErrors = totalErrors + nErr;
                    totalBits   = totalBits + nBits;
                    evmSum      = evmSum + evmS;
                    evmFrames   = evmFrames + evmN;
                    nSym        = nSym + blockSyms;

                    if nSym >= minSym && (~needErrors || totalErrors >= minErrors)
                        break;
                    end
                end

                BER(im, ich, ic, isnr)         = totalErrors / max(totalBits, 1);
                EVM(im, ich, ic, isnr)         = evmSum / max(evmFrames, 1);
                errorCounts(im, ich, ic, isnr) = totalErrors;
                bitCounts(im, ich, ic, isnr)   = totalBits;
                symCounts(im, ich, ic, isnr)   = nSym;

                fprintf('  Eb/N0 = %2d dB | BER = %.3e | errors = %6d | OFDM symbols = %6d\n', ...
                    ebn0Db(isnr), BER(im, ich, ic, isnr), totalErrors, nSym);

                if needErrors && totalErrors == 0
                    needErrors = false;     % cleaner at higher Eb/N0: stop hunting for errors
                end
            end
        end
    end
end

%% 3. Diagnostic figures (one 8-symbol uncoded snapshot per modulation/channel)
for im = 1:nMod
    for ich = 1:nChan
        [~, ~, ~, ~, d] = simulateBlock( ...
            MList(im), false, ich, Nfft, cpLen, evmFrameSyms, 10^(diagnosticEbN0dB/10), ...
            countPaddingInEb, interleaverSizes(im, 1), interleaverSizes(im, 2), ...
            evmFrameSyms, true);
        plotDiagnostics(d, MList(im), modNames{im}, channelNames{ich}, ...
            diagnosticEbN0dB, Nfft, cpLen, figDir);
    end
end

%% 4. BER versus Eb/N0 (one figure per modulation, four curves each)
curveStyles = {'-o', '-s', '-^', '-d'};
for im = 1:nMod
    createFigure(['BER vs Eb/N0 - ' modNames{im}], 900, 600);
    ax = axes; hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    legendText = cell(1, 4);
    curveIdx = 0;

    for ich = 1:nChan
        for ic = 1:nCode
            curveIdx = curveIdx + 1;
            y = reshape(BER(im, ich, ic, :), 1, []);
            e = reshape(errorCounts(im, ich, ic, :), 1, []);
            y(e < minValidErrors) = NaN;        % too few errors: not a reliable point
            semilogy(ax, ebn0Db, y, curveStyles{curveIdx}, ...
                'LineWidth', 1.6, 'MarkerSize', 6);
            legendText{curveIdx} = [channelNames{ich} ', ' codingNames{ic}];
        end
    end

    % Reference for BPSK only: uncoded BPSK over flat Rayleigh fading,
    % Pb = 0.5*(1 - sqrt(g/(1+g))) with g = Eb/N0 (Eb = Es for BPSK).
    if MList(im) == 2
        g = 10.^(ebn0Db/10);
        semilogy(ax, ebn0Db, 0.5*(1 - sqrt(g./(1 + g))), 'k--', 'LineWidth', 1.2);
        legendText{end+1} = 'Theory: uncoded BPSK, Rayleigh';
    end

    set(ax, 'YScale', 'log', 'FontSize', 11);
    xlabel(ax, 'E_b/N_0 (dB)');
    ylabel(ax, 'Bit Error Rate (BER)');
    title(ax, ['BER versus E_b/N_0 - ' modNames{im}]);
    legend(ax, legendText, 'Location', 'southwest', 'FontSize', 9);
    xlim(ax, [min(ebn0Db) max(ebn0Db)]);
    ylim(ax, [1e-6 1]);
    hold(ax, 'off');
    saveCurrentFigure(figDir, ['BER_vs_EbN0_' slugify(modNames{im})]);
end

%% 5. EVM versus Eb/N0 (one figure per modulation, four curves each)
for im = 1:nMod
    createFigure(['EVM vs Eb/N0 - ' modNames{im}], 900, 600);
    ax = axes; hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    legendText = cell(1, 4);
    curveIdx = 0;

    for ich = 1:nChan
        for ic = 1:nCode
            curveIdx = curveIdx + 1;
            y = reshape(EVM(im, ich, ic, :), 1, []);
            plot(ax, ebn0Db, y, curveStyles{curveIdx}, ...
                'LineWidth', 1.6, 'MarkerSize', 6);
            legendText{curveIdx} = [channelNames{ich} ', ' codingNames{ic}];
        end
    end

    set(ax, 'FontSize', 11);
    xlabel(ax, 'E_b/N_0 (dB)');
    ylabel(ax, 'RMS EVM (%)');
    title(ax, ['RMS EVM versus E_b/N_0 - ' modNames{im}]);
    legend(ax, legendText, 'Location', 'northeast', 'FontSize', 9);
    xlim(ax, [min(ebn0Db) max(ebn0Db)]);
    hold(ax, 'off');
    saveCurrentFigure(figDir, ['EVM_vs_EbN0_' slugify(modNames{im})]);
end

%% 6. BER heatmap across all scenarios
nScen         = nMod * nChan * nCode;
scenarioNames = cell(nScen, 1);
berMatrix     = zeros(nScen, nSNR);
row = 0;
for im = 1:nMod
    for ich = 1:nChan
        for ic = 1:nCode
            row = row + 1;
            scenarioNames{row} = [modNames{im} ' | ' ...
                channelNames{ich} ' | ' codingNames{ic}];
            berMatrix(row, :) = reshape(BER(im, ich, ic, :), 1, []);
        end
    end
end

createFigure('BER Heatmap - All Scenarios', 1200, 600);
imagesc(ebn0Db, 1:size(berMatrix, 1), log10(max(berMatrix, 1e-6)));
axis xy; colorbar;
xlabel('E_b/N_0 (dB)');
ylabel('Scenario');
title(sprintf('log_{10}(BER) Heatmap - All %d Scenarios', nScen));
yticks(1:numel(scenarioNames));
yticklabels(scenarioNames);
set(gca, 'TickLabelInterpreter', 'none', 'FontSize', 8);
saveCurrentFigure(figDir, sprintf('BER_heatmap_all_%d_scenarios', nScen));

%% 7. Console summary and results export
fprintf('\n============ BER SUMMARY (Eb/N0 = %g dB) ============\n', ebn0Db(end));
for im = 1:nMod
    fprintf('\n%s\n', modNames{im});
    for ich = 1:nChan
        for ic = 1:nCode
            curve = reshape(BER(im, ich, ic, :), 1, []);
            fprintf('%-36s | %-22s | BER = %.6g\n', ...
                channelNames{ich}, codingNames{ic}, curve(end));
        end
    end
end

results.BER              = BER;
results.EVM              = EVM;
results.errorCounts      = errorCounts;
results.bitCounts        = bitCounts;
results.symCounts        = symCounts;
results.ebn0Db           = ebn0Db;
results.esn0OffsetDb     = esn0OffsetDb;      % Es/N0 = Eb/N0 + offset  [mod x coding]
results.countPaddingInEb = countPaddingInEb;
results.MList            = MList;
results.modNames         = modNames;
results.channelNames     = channelNames;
results.codingNames      = codingNames;
results.Nfft             = Nfft;
results.cpLen            = cpLen;
save('ofdm_project_results_ebn0_smooth.mat', 'results');

fprintf('\nResults saved to ofdm_project_results_ebn0_smooth.mat\n');
fprintf('Figures saved in: %s\n', figDir);
fprintf('Total run time: %.1f s\n', toc(tStart));
end

%% ========================================================================
function [nErrors, nInfoBits, evmSum, nEvmFrames, d] = simulateBlock( ...
        M, useCoding, channelType, Nfft, cpLen, nSym, ebn0Linear, ...
        countPaddingInEb, interRows, interCols, evmFrameSyms, keepDiagnostics)
% SIMULATEBLOCK  Simulate nSym OFDM symbols at once (vectorised).
%
%   ebn0Linear is Eb/N0; it is converted here to the symbol SNR Es/N0 that
%   sets the noise level. channelType: 1 = flat Rayleigh, 2 = freq.-selective.
%   Returns the error count, the number of information bits, the SUM of the
%   per-frame RMS EVM values (frame = evmFrameSyms symbols) and the number of
%   frames, so the caller can average EVM over many blocks.

k = log2(M);
bitsPerSym = Nfft * k;
nInfo      = infoBitsPerOFDMSymbol(M, useCoding, Nfft);

% ---- Transmitter: bits -> coding -> interleaving -> symbol mapping ----
infoBits = rand(nInfo, nSym) < 0.5;                       % nInfo x nSym (logical)
if useCoding
    % Repeat each information bit 5 times; zero-pad to the full symbol capacity.
    encoded = [repelem(double(infoBits), 5, 1); zeros(bitsPerSym - 5*nInfo, nSym)];
else
    encoded = double(infoBits);
end

perm = blockInterleave((1:bitsPerSym).', interRows, interCols);   % y = x(perm)
encodedInterleaved = encoded(perm, :);                            % interleave every column
symbols = mapBitsToSymbols(encodedInterleaved(:), M);             % columns stay contiguous
txGrid  = reshape(symbols, Nfft, nSym);

% ---- IFFT and cyclic prefix ----
txUseful = ifft(ifftshift(txGrid, 1), Nfft, 1) * sqrt(Nfft);
if cpLen > 0
    txBlocks = [txUseful(end-cpLen+1:end, :); txUseful];
else
    txBlocks = txUseful;
end

% ---- Eb/N0 -> Es/N0 -> noise variance ----
if countPaddingInEb
    esn0Linear = ebn0Linear * nInfo / Nfft;               % exact info-bit count
else
    esn0Linear = ebn0Linear * k * codeRateOf(useCoding);  % nominal rate
end
signalPower = mean(abs(txBlocks(:)).^2);
noiseVar    = signalPower / esn0Linear;                   % N0 (complex noise variance)

% ---- Channel ----
if channelType == 1
    % Flat Rayleigh fading: one complex gain per OFDM symbol, all subcarriers.
    h = (randn(1, nSym) + 1i*randn(1, nSym)) / sqrt(2);
    Htrue = repmat(h, Nfft, 1);
    channelOut = txBlocks .* repmat(h, size(txBlocks, 1), 1);
else
    % Frequency-selective Rayleigh fading (assignment model): independent
    % complex gain on every subcarrier, applied in the frequency domain.
    Htrue = (randn(Nfft, nSym) + 1i*randn(Nfft, nSym)) / sqrt(2);
    Yfreq   = Htrue .* txGrid;
    yUseful = ifft(ifftshift(Yfreq, 1), Nfft, 1) * sqrt(Nfft);
    if cpLen > 0
        channelOut = [yUseful(end-cpLen+1:end, :); yUseful];
    else
        channelOut = yUseful;
    end
end

% ---- AWGN, CP removal, FFT ----
noise    = sqrt(noiseVar/2) * (randn(size(channelOut)) + 1i*randn(size(channelOut)));
rxBlocks = channelOut + noise;
yUsefulRx = rxBlocks(cpLen+1:cpLen+Nfft, :);
rxGrid   = fftshift(fft(yUsefulRx, Nfft, 1), 1) / sqrt(Nfft);

% ---- Zero-forcing equalisation (perfect CSI) ----
regularization = 1e-10;
eqGrid = rxGrid .* conj(Htrue) ./ (abs(Htrue).^2 + regularization);

% ---- RMS EVM, averaged per frame of evmFrameSyms OFDM symbols ----
nEvmFrames = nSym / evmFrameSyms;
errPerSym  = sum(abs(eqGrid - txGrid).^2, 1);             % 1 x nSym
powPerSym  = sum(abs(txGrid).^2, 1);
errPerFrm  = sum(reshape(errPerSym, evmFrameSyms, nEvmFrames), 1);
powPerFrm  = sum(reshape(powPerSym, evmFrameSyms, nEvmFrames), 1);
evmFrames  = sqrt(errPerFrm ./ max(powPerFrm, eps)) * 100;
evmSum     = sum(evmFrames);

% ---- Receiver: demapping -> deinterleaving -> (optional) majority vote ----
codedRx  = demapSymbolsToBits(eqGrid(:), M);              % logical column
codedMat = reshape(codedRx, bitsPerSym, nSym);
decoded  = false(bitsPerSym, nSym);
decoded(perm, :) = codedMat;                              % inverse of the interleaver

if useCoding
    groups = reshape(double(decoded(1:5*nInfo, :)), 5, []);       % groups of 5 copies
    recoveredBits = reshape(sum(groups, 1) >= 3, nInfo, nSym);    % majority vote
else
    recoveredBits = decoded;
end

nErrors   = nnz(recoveredBits ~= infoBits);
nInfoBits = numel(infoBits);

% ---- Optional snapshot of intermediate signals for diagnostic plots ----
d = [];
if keepDiagnostics
    d.txGrid     = txGrid;
    d.txBlocks   = txBlocks;
    d.rxBlocks   = rxBlocks;
    d.rxGrid     = rxGrid;
    d.eqGrid     = eqGrid;
    d.Htrue      = Htrue;
    d.evmPercent = evmSum / nEvmFrames;
end
end

%% ========================================================================
function plotDiagnostics(d, M, modName, channelName, ebn0Db, Nfft, cpLen, figDir)
% PLOTDIAGNOSTICS  Generate four diagnostic figures for one scenario.
%
%   A: transmitter        - ideal constellation, OFDM grid, TX waveform
%   B: transmit/channel   - transmit spectrum, received waveform
%   C: channel response   - magnitude and phase in ONE image (2 plots)
%   D: receiver           - constellation before / after equalisation

idealLabels = (0:M-1).';
idealBits   = labelsToBits(idealLabels, log2(M));
idealConstellation = mapBitsToSymbols(idealBits, M);
tag = [slugify(modName) '_' slugify(channelName)];
nSamples = min(size(d.txBlocks, 1), Nfft + cpLen);

%% Figure A: ideal constellation, transmitted grid, TX waveform
createFigure([modName ' diagnostics A - Transmitter'], 1400, 450);

subplot(1, 3, 1);
plot(real(idealConstellation), imag(idealConstellation), 'bo', ...
    'MarkerFaceColor', 'b', 'MarkerSize', 6);
axis equal; grid on;
xlabel('In-phase'); ylabel('Quadrature');
title(['Ideal constellation: ' modName]);

subplot(1, 3, 2);
imagesc(1:size(d.txGrid, 2), 1:Nfft, abs(d.txGrid));
axis xy; colorbar;
xlabel('OFDM symbol index'); ylabel('Subcarrier index');
title('Transmitted OFDM grid |X[k,m]|');

subplot(1, 3, 3);
plot(0:nSamples-1, real(d.txBlocks(1:nSamples, 1)), 'b-'); hold on;
plot(0:nSamples-1, imag(d.txBlocks(1:nSamples, 1)), 'r--'); hold off;
grid on; xlabel('Sample index'); ylabel('Amplitude');
title('TX waveform (first OFDM symbol)');
legend('Real', 'Imaginary', 'Location', 'best');

sgtitle([modName ' | ' channelName ' | Transmitter diagnostics | E_b/N_0 = ' ...
    num2str(ebn0Db) ' dB']);
saveCurrentFigure(figDir, ['Diagnostics_A_Transmitter_' tag]);

%% Figure B: transmit spectrum and received waveform
createFigure([modName ' diagnostics B - Transmit/Channel'], 1100, 450);

tx    = d.txBlocks(:);
nSpec = 4 * 2^nextpow2(numel(tx));
spec  = fftshift(fft(tx, nSpec));
sampleRate = Nfft * 15000;                % assumes 15 kHz subcarrier spacing (LTE-like)
freq   = (-nSpec/2:nSpec/2-1) * (sampleRate / nSpec);
specDb = 20*log10(abs(spec) / (max(abs(spec)) + eps) + 1e-12);

subplot(1, 2, 1);
plot(freq/1e6, specDb, 'LineWidth', 1);
grid on; xlabel('Frequency (MHz)'); ylabel('Normalized magnitude (dB)');
title('Transmit spectrum');

subplot(1, 2, 2);
plot(0:nSamples-1, real(d.rxBlocks(1:nSamples, 1)), 'b-'); hold on;
plot(0:nSamples-1, imag(d.rxBlocks(1:nSamples, 1)), 'r--'); hold off;
grid on; xlabel('Sample index'); ylabel('Amplitude');
title('RX waveform (first OFDM symbol)');
legend('Real', 'Imaginary', 'Location', 'best');

sgtitle([modName ' | ' channelName ' | Transmit/channel diagnostics | E_b/N_0 = ' ...
    num2str(ebn0Db) ' dB']);
saveCurrentFigure(figDir, ['Diagnostics_B_Transmit_Channel_' tag]);

%% Figure C: channel magnitude and phase in one image (two plots)
% The wrapped phase is plotted: with independent per-subcarrier fading the
% phase is uncorrelated across k, so unwrapping would be meaningless.
createFigure([modName ' channel magnitude and phase'], 1200, 450);
H = d.Htrue(:, 1);

subplot(1, 2, 1);
plot(1:Nfft, abs(H), 'b-', 'LineWidth', 1.1);
grid on; xlim([1 Nfft]);
xlabel('Subcarrier index'); ylabel('|H[k]|');
title('Channel magnitude response');

subplot(1, 2, 2);
plot(1:Nfft, angle(H), 'r.-', 'LineWidth', 0.8, 'MarkerSize', 6);
grid on; xlim([1 Nfft]); ylim([-pi pi]);
yticks([-pi -pi/2 0 pi/2 pi]);
yticklabels({'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});
xlabel('Subcarrier index'); ylabel('Phase (rad)');
title('Channel phase response');

sgtitle([modName ' | ' channelName ' | Channel magnitude and phase']);
saveCurrentFigure(figDir, ['Channel_Magnitude_and_Phase_' tag]);

%% Figure D: constellations before and after equalisation
createFigure([modName ' diagnostics D - Receiver'], 1100, 500);

subplot(1, 2, 1);
plot(real(d.rxGrid(:)), imag(d.rxGrid(:)), '.', 'Color', [0.85 0.25 0.2]);
axis equal; grid on;
xlabel('In-phase'); ylabel('Quadrature');
title('Before equalization');

subplot(1, 2, 2);
plot(real(d.eqGrid(:)), imag(d.eqGrid(:)), '.', 'Color', [0.1 0.45 0.85]);
hold on;
plot(real(idealConstellation), imag(idealConstellation), ...
    'kx', 'MarkerSize', 8, 'LineWidth', 1.4);
hold off; axis equal; grid on;
xlabel('In-phase'); ylabel('Quadrature');
title(['After equalization (EVM = ' num2str(d.evmPercent, '%.1f') '%)']);
legend('Equalized symbols', 'Ideal points', 'Location', 'best');

sgtitle([modName ' | ' channelName ' | Receiver constellation diagnostics']);
saveCurrentFigure(figDir, ['Diagnostics_D_Receiver_' tag]);
end

%% ========================================================================
% Energy / rate helpers
% ========================================================================
function R = codeRateOf(useCoding)
% Nominal code rate: 1 uncoded, 1/5 for the repetition code.
if useCoding, R = 1/5; else, R = 1; end
end

function n = infoBitsPerOFDMSymbol(M, useCoding, Nfft)
% Information bits carried by one OFDM symbol (padding excluded).
bitsPerOFDMSymbol = Nfft * log2(M);
if useCoding
    n = floor(bitsPerOFDMSymbol / 5);      % BPSK: 51, 16-QAM: 204
else
    n = bitsPerOFDMSymbol;
end
end

%% ========================================================================
% Utility functions
% ========================================================================
function createFigure(figName, widthPx, heightPx)
% Create a white figure of a fixed pixel size so saved PNGs are consistent.
fig = figure('Name', figName, 'Color', 'w', 'NumberTitle', 'off');
pos = fig.Position;
fig.Position = [pos(1) pos(2) widthPx heightPx];
end

function saveCurrentFigure(figDir, fileStem)
% Save the current figure as a PNG file in figDir.
if ~exist(figDir, 'dir')
    mkdir(figDir);
end
drawnow;
saveas(gcf, fullfile(figDir, [fileStem '.png']));
end

function out = slugify(in)
% Convert a title into a lowercase, file-name-safe string.
out = lower(regexprep(char(in), '[^A-Za-z0-9]+', '_'));
out = regexprep(out, '(^_+|_+$)', '');
end

function bits = labelsToBits(labels, k)
% Convert integer labels to a bit stream (most significant bit first).
labels = labels(:);
bits = zeros(numel(labels) * k, 1);
for r = 1:numel(labels)
    for b = 1:k
        bits((r-1)*k + b) = bitget(uint32(labels(r)), k - b + 1);
    end
end
end

function symbols = mapBitsToSymbols(bits, M)
% Map bits to unit-average-power symbols: BPSK or Gray-coded 16-QAM.
bits = double(bits(:));
k = log2(M);
if mod(numel(bits), k) ~= 0
    error('Input bit count must be divisible by log2(M).');
end
B = reshape(bits, k, []).';

switch M
    case 2
        symbols = 1 - 2*B(:, 1);                      % 0 -> +1, 1 -> -1
    case 16
        I = grayPairToLevel(B(:, 1), B(:, 2));
        Q = grayPairToLevel(B(:, 3), B(:, 4));
        symbols = (I + 1i*Q) / sqrt(10);
    otherwise
        error('Supported M values are 2 and 16.');
end
symbols = symbols(:);
end

function bits = demapSymbolsToBits(symbols, M)
% Hard-decision demapper; exact inverse of mapBitsToSymbols.
symbols = symbols(:);
switch M
    case 2
        bits = double(real(symbols) < 0);
    case 16
        BI = grayLevelToPair(real(symbols) * sqrt(10));
        BQ = grayLevelToPair(imag(symbols) * sqrt(10));
        bits = reshape([BI BQ].', [], 1);
    otherwise
        error('Supported M values are 2 and 16.');
end
bits = logical(bits(:));
end

function level = grayPairToLevel(b1, b2)
% Gray mapping of a bit pair to a 4-PAM level: 00 -> -3, 01 -> -1, 11 -> +1, 10 -> +3.
level = zeros(size(b1));
level(b1 == 0 & b2 == 0) = -3;
level(b1 == 0 & b2 == 1) = -1;
level(b1 == 1 & b2 == 1) =  1;
level(b1 == 1 & b2 == 0) =  3;
end

function B = grayLevelToPair(x)
% Hard-decision inverse of grayPairToLevel (decision thresholds at -2, 0, +2).
B = zeros(numel(x), 2);
idx = x < -2;            B(idx, :) = repmat([0 0], sum(idx), 1);
idx = x >= -2 & x < 0;   B(idx, :) = repmat([0 1], sum(idx), 1);
idx = x >= 0 & x < 2;    B(idx, :) = repmat([1 1], sum(idx), 1);
idx = x >= 2;            B(idx, :) = repmat([1 0], sum(idx), 1);
end

function y = blockInterleave(x, nRows, nCols)
% Block interleaver: write column-wise, read row-wise. Spreads adjacent
% bits apart so burst errors are distributed before decoding.
A = reshape(x(:), nRows, nCols);
y = reshape(A.', [], 1);
end


%% ======================================================================
%  PART 4: Channel coding over AWGN
%  ======================================================================
function run_part4_channel_coding()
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
end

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
