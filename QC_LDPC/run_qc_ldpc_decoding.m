%% QC-LDPC DECODING AND DIAGNOSTICS
%
% This script demonstrates one transmission through an AWGN channel.
% It generates a QC-LDPC code, transmits one codeword, decodes it
% using belief propagation, and investigates the decoder behaviour.
%
% The script displays:
%   1. The final decoding result.
%   2. The syndrome weight.
%   3. The LLR evolution of automatically identified unstable bits.
%   4. The number of hard-decision changes during decoding.
%   5. The final incorrect bit positions.

clear;
clc;
close all;

rng(17, 'twister');

%% 1. USER-CHANGEABLE PARAMETERS

% Code construction
K = 96;
N = 192;

rowWeight = 6;
colWeight = 3;

minGirth = 6;

% Channel and decoder
EbN0dB = 2;
maxIterations = 30;

% Visualization
maxTrackedBits = 20;

%% 2. ADD PROJECT FUNCTIONS TO MATLAB PATH

projectRoot = fileparts(fileparts(mfilename('fullpath')));

addpath(genpath(fullfile(projectRoot, 'functions')));

%% 3. GENERATE QC-LDPC CODE

[HqcRaw, qcShifts] = makeQCLDPC( ...
    K, N, rowWeight, colWeight, minGirth);

[Hqc, Gqc, permutationQC, rankQC] = ...
    systematicizeParityCheck(HqcRaw);

nQC = size(Hqc, 2);
kQC = size(Gqc, 1);

RQC = kQC / nQC;

%% 4. BUILD DECODER

decoderQC = buildLDPCDecoder(Hqc);

%% 5. GENERATE RANDOM INFORMATION BLOCK

data = randi([0 1], 1, kQC);

codeword = mod(data * Gqc, 2);

%% 6. BPSK MODULATION

% Bit 0 -> +1
% Bit 1 -> -1

txSymbols = 1 - 2 * codeword;

%% 7. AWGN CHANNEL

gammaB = 10^(EbN0dB / 10);

% Unit-variance AWGN and actual code rate normalization.
alpha = sqrt(2 * RQC * gammaB);

rxSymbols = alpha * txSymbols + randn(1, nQC);

%% 8. CHANNEL LLR

% LLR = log(P(y|0) / P(y|1))
% For unit-variance AWGN: LLR = 2 * alpha * y.

channelLLR = 2 * alpha * rxSymbols;

%% 9. ITERATIVE LDPC DECODING

[decodedWord, converged, iterations, ...
    llrHistory, trace] = ...
    ldpcBPDecode(channelLLR, Hqc, decoderQC, maxIterations);

%% 10. IDENTIFY UNSTABLE BITS

unstableBits = trace.unstableBitIndices;

if ~isempty(unstableBits)

    flipCounts = trace.bitFlipCount(unstableBits);

    % Sort by descending flip count.
    [~, order] = sort(flipCounts, 'descend');

    sortedUnstableBits = unstableBits(order);

    % Plot the most unstable bits if there are too many.
    numToPlot = min(maxTrackedBits, numel(sortedUnstableBits));

    trackedBits = sortedUnstableBits(1:numToPlot);

    fprintf('\nUnstable bits: %d\n', numel(unstableBits));

    unstableTable = table( ...
        unstableBits, ...
        trace.bitFlipCount(unstableBits), ...
        'VariableNames', {'BitIndex', 'FlipCount'});

    disp(unstableTable);

    plotLLRHistory(llrHistory, trackedBits);

else

    fprintf('\nNo hard-decision changes occurred during decoding.\n');

end

%% 11. CONVERGENCE VISUALIZATION

plotLDPCConvergence(trace, 'QC-LDPC');

%% 12. FINAL DECODING ANALYSIS

finalSyndrome = mod(Hqc * decodedWord.', 2);

decodedData = decodedWord(1:kQC);

informationErrorIndices = find(decodedData ~= data);

codewordErrorIndices = find(decodedWord ~= codeword);

numInformationErrors = numel(informationErrorIndices);
numCodewordErrors = numel(codewordErrorIndices);

%% 13. DISPLAY RESULTS

fprintf('\n========== QC-LDPC DECODING RESULTS ==========\n');

fprintf('Codeword length: %d\n', nQC);
fprintf('Information length: %d\n', kQC);
fprintf('Code rate: %.4f\n', RQC);

fprintf('Eb/N0: %.1f dB\n', EbN0dB);
fprintf('Maximum iterations: %d\n', maxIterations);
fprintf('Iterations performed: %d\n', iterations);

fprintf('Converged: %d\n', converged);
fprintf('Final syndrome weight: %d\n', nnz(finalSyndrome));

fprintf('Unstable bits: %d\n', numel(unstableBits));
fprintf('Bits with multiple flips: %d\n', ...
    numel(trace.multipleFlipBitIndices));

fprintf('Information bit errors: %d\n', numInformationErrors);
fprintf('Codeword bit errors: %d\n', numCodewordErrors);

fprintf('Information block decoded correctly: %d\n', ...
    isequal(decodedData, data));

if ~isempty(informationErrorIndices)
    fprintf('Incorrect information bit positions:\n');
    disp(informationErrorIndices.');
end

if ~isempty(codewordErrorIndices)
    fprintf('Incorrect codeword bit positions:\n');
    disp(codewordErrorIndices.');
end

fprintf('==============================================\n');
