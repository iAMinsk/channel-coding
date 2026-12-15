%% LDPC TANNER GRAPH AND LLR VISUALIZATION

clear;
clc;
close all;

rng(17,'twister');

% functions path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projectRoot, 'functions'));



%% 1. GENERATE QC-LDPC CODE

K = 96;
N = 192;

rowWeight = 6;
colWeight = 3;

minGirth = 10;

[HqcRaw,qcBase] = makeQCLDPC( ...
    K,N,rowWeight,colWeight,minGirth);
nLDPC = size(Hldpc,2);
kLDPC = size(Gldpc,1);

Rldpc = kLDPC/nLDPC;

% Build the decoder edge lists
ldpcDecoder = buildLDPCDecoder(Hldpc);

fprintf('\n========== QC-LDPC VISUALIZATION ==========\n');

fprintf('Code length: %d\n',nLDPC);
fprintf('Information bits: %d\n',kLDPC);
fprintf('Code rate: %.4f\n',Rldpc);

%% 2. TANNER GRAPH VISUALIZATION

% Start from variable node 1.
% Display at most 6 variable nodes and 3 check nodes.

%[variableNodes,checkNodes] = ...
%    plotTannerGraph(Hldpc,'local',1,12,8);

%% TANNER GRAPH VISUALIZATION

[variableNodes,checkNodes] = ...
    plotTannerGraph(Hldpc,'full');

%% SELECT BITS FOR LLR VISUALIZATION

trackedBits = variableNodes(1:min(4,numel(variableNodes)));




fprintf('\nSelected variable nodes:\n');
disp(variableNodes);

fprintf('Selected check nodes:\n');
disp(checkNodes);

%% 3. GENERATE A RANDOM INFORMATION BLOCK

data = randi([0 1],1,kLDPC);

% LDPC encoding
codeword = mod(data*Gldpc,2);

%% 4. BPSK MODULATION

% Mapping:
% 0 -> +1
% 1 -> -1

txSymbols = 1-2*codeword;

%% 5. AWGN CHANNEL

EbN0dB = 2;

gammaB = 10^(EbN0dB/10);

% Consistent with the existing Monte Carlo simulation
alpha = sqrt(2*Rldpc*gammaB);

noise = randn(1,nLDPC);

rxSymbols = alpha*txSymbols+noise;

%% 6. CALCULATE CHANNEL LLR

% Noise variance = 1
% LLR = 2*alpha*y

channelLLR = 2*alpha*rxSymbols;

%% 7. ITERATIVE LDPC DECODING

maxIterations = 15;

[decodedWord,converged,iterations,llrHistory] = ...
    ldpcBPDecode(channelLLR,Hldpc, ...
    ldpcDecoder,maxIterations);

%% 8. SELECT BITS FOR LLR VISUALIZATION

% Use four variable nodes from the selected Tanner subgraph.

numTrackedBits = min(4,numel(variableNodes));

trackedBits = variableNodes(1:numTrackedBits);

% Plot their LLR evolution
plotLLRHistory(llrHistory,trackedBits);

%% 9. DISPLAY DECODING RESULTS

finalSyndrome = mod(Hldpc*decodedWord.',2);

fprintf('\n========== DECODING RESULTS ==========\n');

fprintf('Eb/N0: %.1f dB\n',EbN0dB);

fprintf('Maximum iterations: %d\n',maxIterations);

fprintf('Iterations performed: %d\n',iterations);

fprintf('Decoder converged: %d\n',converged);

fprintf('Final syndrome weight: %d\n',sum(finalSyndrome));

fprintf('Information block decoded correctly: %d\n', ...
    isequal(decodedWord(1:kLDPC),data));

fprintf('\nTracked variable nodes:\n');
disp(trackedBits);

fprintf('Number of LLR snapshots: %d\n',size(llrHistory,2));
