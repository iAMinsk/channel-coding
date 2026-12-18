%% QC-LDPC PERFORMANCE SIMULATION
%
% Measures BER, BLER and FER over a range of Eb/N0 values.
% This script is intended for statistical performance evaluation,
% not for inspecting the internal behaviour of a single decoding run.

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
EbN0dB = -2:1:10;
maxIterations = 30;

% Monte Carlo simulation
maxFrames = 2000;
blocksPerFrame = 4;

% Stop each SNR simulation after this many information-bit errors,
% or after maxFrames have been completed.
targetBitErrors = 200;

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

%% 5. RUN PERFORMANCE SIMULATION

statsQC = simulateCodePerformance( ...
    'QC-LDPC', ...
    'ldpc', ...
    EbN0dB, ...
    maxFrames, ...
    blocksPerFrame, ...
    Hqc, ...
    Gqc, ...
    decoderQC, ...
    maxIterations, ...
    targetBitErrors);

%% 6. PLOT PERFORMANCE

plotCodePerformance(statsQC);

%% 7. DISPLAY RESULTS

results = table( ...
    statsQC.EbN0dB.', ...
    statsQC.BER.', ...
    statsQC.BLER.', ...
    statsQC.FER.', ...
    statsQC.bitErrors.', ...
    statsQC.totalInformationBits.', ...
    statsQC.numFramesSimulated.', ...
    statsQC.BER95Upper.', ...
    'VariableNames', { ...
        'EbN0_dB', ...
        'BER', ...
        'BLER', ...
        'FER', ...
        'BitErrors', ...
        'InformationBits', ...
        'FramesSimulated', ...
        'BER95Upper'});

disp(results);

%% END
