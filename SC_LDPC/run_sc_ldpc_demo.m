%% SC-LDPC CONSTRUCTION AND DECODING DEMONSTRATION

clear;
clc;
close all;

rng(25,'twister');


% functions path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));



%% 1. SC-LDPC CONSTRUCTION

L = 8;
Z = 16;

[HscRaw,scShifts,scDelays] = makeSCLDPC(L,Z);

% Obtain systematic encoding structure.
[Hsc,Gsc,permSC,rankSC] = ...
    systematicizeParityCheck(full(HscRaw));

nSC = size(Gsc,2);
kSC = size(Gsc,1);

RSC = kSC/nSC;

decoderSC = buildLDPCDecoder(Hsc);

fprintf('\n========== SC-LDPC PARAMETERS ==========\n');

fprintf('Code length: %d\n',nSC);

fprintf('Information bits: %d\n',kSC);

fprintf('Parity-check rank: %d\n',rankSC);

fprintf('Code rate: %.4f\n',RSC);

%% 2. DISPLAY THE SC-LDPC MATRIX

figure('Name','SC-LDPC Parity-Check Matrix', ...
    'Color','w');

spy(HscRaw);

title('SC-LDPC Parity-Check Matrix');

xlabel('Variable-node index');

ylabel('Check-node index');

%% 3. DISPLAY THE SC-LDPC TANNER GRAPH

% Use the systematic variable ordering used by the decoder.
% A local graph is more readable than the complete graph.

[variableNodes,checkNodes] = ...
    plotTannerGraph(Hsc,'local',1,12,8);

fprintf('\nTracked variable nodes:\n');

disp(variableNodes);

fprintf('Selected check nodes:\n');

disp(checkNodes);

% Optional: display every node in the graph.
% This can be very dense for SC-LDPC.

% plotTannerGraph(Hsc,'full');

%% 4. RANDOM INFORMATION BLOCK

data = randi([0 1],1,kSC);

%% 5. ENCODING

codeword = mod(data*Gsc,2);

%% 6. BPSK MODULATION

% 0 -> +1
% 1 -> -1

txSymbols = 1-2*codeword;

%% 7. AWGN CHANNEL

EbN0dB = 2;

gammaB = 10^(EbN0dB/10);

alpha = sqrt(2*RSC*gammaB);

rxSymbols = alpha*txSymbols + ...
    randn(size(txSymbols));

%% 8. CHANNEL LLR

% Unit noise variance:
% LLR = 2*alpha*y

channelLLR = 2*alpha*rxSymbols;

%% 9. ITERATIVE DECODING

maxIterations = 20;

[decodedWord,converged,iterations,llrHistory,trace] = ...
    ldpcBPDecode(channelLLR,Hsc, ...
    decoderSC,maxIterations);

%% 10. LLR VISUALIZATION

% Track four variable nodes from the Tanner graph.

numTrackedBits = min(4,numel(variableNodes));

trackedBits = variableNodes(1:numTrackedBits);

plotLLRHistory(llrHistory,trackedBits);

%% 11. CONVERGENCE VISUALIZATION

plotLDPCConvergence(trace,'SC-LDPC');

%% 12. DECODING RESULTS

finalSyndrome = mod(Hsc*decodedWord.',2);

decodedData = decodedWord(1:kSC);

fprintf('\n========== SC-LDPC DECODING RESULTS ==========\n');

fprintf('Eb/N0: %.1f dB\n',EbN0dB);

fprintf('Maximum iterations: %d\n',maxIterations);

fprintf('Iterations performed: %d\n',iterations);

fprintf('Converged: %d\n',converged);

fprintf('Final syndrome weight: %d\n',sum(finalSyndrome));

fprintf('Information block decoded correctly: %d\n', ...
    isequal(decodedData,data));

fprintf('Information bit errors: %d\n', ...
    sum(decodedData~=data));

fprintf('\nSC-LDPC demonstration completed.\n');
