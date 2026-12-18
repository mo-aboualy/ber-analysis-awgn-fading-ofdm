clear; clc; close all;

%% Parameters
n = 15;
k = 11;
Rc = k / n;                 % Code rate
num_blocks = 1e5;           % Number of blocks
num_bits = num_blocks * k;  % Total information bits

EbN0_dB = 0:1:9;
BER_coded   = zeros(1, length(EbN0_dB));
BER_uncoded = zeros(1, length(EbN0_dB));

%% Generate random bits
bits = randi([0 1], num_bits, 1);

%% Hamming (15,11) encoding
coded_bits = encode(bits, n, k, 'hamming/binary');

%% BPSK modulation (0 -> -1, 1 -> +1)
tx_coded   = 2 * coded_bits - 1;
tx_uncoded = 2 * bits - 1;

%% Simulation loop
for i = 1:length(EbN0_dB)
    EbN0 = 10^(EbN0_dB(i) / 10);

    % ----- Coded BPSK (Eb is per information bit) -----
    sigma_coded = sqrt(1 / (2 * Rc * EbN0));
    rx_coded = tx_coded + sigma_coded * randn(size(tx_coded));

    rx_bits_coded = double(rx_coded >= 0);              % Hard decision
    decoded_bits  = decode(rx_bits_coded, n, k, 'hamming/binary');
    BER_coded(i)  = sum(bits ~= decoded_bits) / num_bits;

    % ----- Uncoded BPSK -----
    sigma_uncoded = sqrt(1 / (2 * EbN0));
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

% Vertical line at the crossover point
xline(4, '--k', 'Coding is better for E_b/N_0 > 4 dB', ...
      'LineWidth', 1.3, ...
      'LabelVerticalAlignment', 'bottom', ...
      'LabelHorizontalAlignment', 'right', ...
      'HandleVisibility', 'off');   % keeps it out of the legend
