
%% QC-LDPC DECODING AND VISUALIZATION

clear;
clc;
close all;

rng(17, 'twister');

% Add shared functions to MATLAB path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projectRoot, 'functions'));

%% SIMULATION PARAMETERS

EbN0dB = 2;
maxIterations = 15;

%% 1. GENERATE QC-LDPC CODE

%% 1. GENERATE QC-LDPC CODE

K = 96;
N = 192;

rowWeight = 6;
colWeight = 3;

minGirth = 6;

[HqcRaw,qcBase] = makeQCLDPC( ...
    K,N,rowWeight,colWeight,minGirth);

[Hqc,Gqc,permutationQC,rankQC] = ...
    systematicizeParityCheck(HqcRaw);

nQC = size(Hqc,2);
kQC = size(Gqc,1);

RQC = kQC/nQC;
%% 2. BUILD DECODER

decoderQC = buildLDPCDecoder(Hqc);

%% 3. GENERATE RANDOM INFORMATION BLOCK

data = randi([0 1], 1, kQC);

codeword = mod(data * Gqc, 2);

%% 4. BPSK MODULATION

% 0 -> +1
% 1 -> -1

txSymbols = 1 - 2*codeword;

%% 5. AWGN CHANNEL

gammaB = 10^(EbN0dB/10);

% Unit-variance AWGN
alpha = sqrt(2*RQC*gammaB);

rxSymbols = alpha*txSymbols + randn(1, nQC);

%% 6. CHANNEL LLR

% LLR = log(P(y|0)/P(y|1))
% For unit noise variance: LLR = 2*alpha*y

channelLLR = 2*alpha*rxSymbols;

%% 7. ITERATIVE LDPC DECODING

[decodedWord, converged, iterations, ...
    llrHistory, trace] = ...
    ldpcBPDecode(channelLLR, Hqc, ...
    decoderQC, maxIterations);

%% 9. LLR VISUALIZATION

numTrackedBits = min(4, numel(variableNodes));

trackedBits = variableNodes(1:numTrackedBits);

plotLLRHistory(llrHistory, trackedBits);

%% 10. CONVERGENCE VISUALIZATION

plotLDPCConvergence(trace, 'QC-LDPC');

%% 11. DECODING RESULTS

finalSyndrome = mod(Hqc*decodedWord.', 2);

decodedData = decodedWord(1:kQC);

fprintf('\n========== QC-LDPC DECODING RESULTS ==========\n');

fprintf('Eb/N0: %.1f dB\n', EbN0dB);
fprintf('Maximum iterations: %d\n', maxIterations);
fprintf('Iterations performed: %d\n', iterations);
fprintf('Converged: %d\n', converged);
fprintf('Final syndrome weight: %d\n', sum(finalSyndrome));

fprintf('Information block decoded correctly: %d\n', ...
    isequal(decodedData, data));

fprintf('Information bit errors: %d\n', ...
    sum(decodedData ~= data));

%% END
