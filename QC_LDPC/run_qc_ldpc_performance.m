
%% QC-LDPC PERFORMANCE SIMULATION

clear;
clc;
close all;

rng(17, 'twister');

% Add shared functions to MATLAB path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projectRoot, 'functions'));

%% SIMULATION PARAMETERS

EbN0dB = -2:2:8;

numFrames = 200;
blocksPerFrame = 4;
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

decoderQC = buildLDPCDecoder(Hqc);
%% 2. RUN PERFORMANCE SIMULATION

statsQC = simulateCodePerformance( ...
    'QC-LDPC', ...
    'ldpc', ...
    EbN0dB, ...
    numFrames, ...
    blocksPerFrame, ...
    Hqc, ...
    Gqc, ...
    decoderQC, ...
    maxIterations);

%% 3. PLOT PERFORMANCE

plotCodePerformance(statsQC);

%% 4. DISPLAY RESULTS

results = table( ...
    EbN0dB.', ...
    statsQC.BER.', ...
    statsQC.BLER.', ...
    statsQC.FER.', ...
    'VariableNames', ...
    {'EbN0_dB', 'BER', 'BLER', 'FER'});

disp(results);

%% END
