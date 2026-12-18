
%% SC-LDPC DECODING AND VISUALIZATION

clear;
clc;
close all;

rng(25, 'twister');

% Add shared functions to MATLAB path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));

%% SIMULATION PARAMETERS

L = 8;
Z = 16;

EbN0dB = 2;
maxIterations = 20;

%% 1. GENERATE SC-LDPC CODE

[HscRaw, scShifts, scDelays] = makeSCLDPC(L, Z);

[Hsc, Gsc, permutationSC, rankSC] = ...
    systematicizeParityCheck(full(HscRaw));

nSC = size(Hsc, 2);
kSC = size(Gsc, 1);

RSC = kSC/nSC;

%% 2. BUILD DECODER

decoderSC = buildLDPCDecoder(Hsc);

%% 3. GENERATE RANDOM INFORMATION BLOCK

data = randi([0 1], 1, kSC);

codeword = mod(data * Gsc, 2);

%% 4. BPSK MODULATION

% 0 -> +1
% 1 -> -1

txSymbols = 1 - 2*codeword;

%% 5. AWGN CHANNEL

gammaB = 10^(EbN0dB/10);

% Unit-variance AWGN
alpha = sqrt(2*RSC*gammaB);

rxSymbols = alpha*txSymbols + randn(1, nSC);

%% 6. CHANNEL LLR

% LLR = 2*alpha*y

channelLLR = 2*alpha*rxSymbols;

%% 7. ITERATIVE LDPC DECODING

[decodedWord, converged, iterations, ...
    llrHistory, trace] = ...
    ldpcBPDecode(channelLLR, Hsc, ...
    decoderSC, maxIterations);




%% 9. LLR VISUALIZATION

numTrackedBits = min(4, numel(variableNodes));

trackedBits = variableNodes(1:numTrackedBits);

plotLLRHistory(llrHistory, trackedBits);

%% 10. CONVERGENCE VISUALIZATION

plotLDPCConvergence(trace, 'SC-LDPC');

%% 11. DECODING RESULTS

finalSyndrome = mod(Hsc*decodedWord.', 2);

decodedData = decodedWord(1:kSC);

fprintf('\n========== SC-LDPC DECODING RESULTS ==========\n');

fprintf('Spatial sections: %d\n', L);
fprintf('Lifting factor: %d\n', Z);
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
