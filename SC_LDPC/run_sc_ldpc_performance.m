
%% SC-LDPC PERFORMANCE SIMULATION

clear;
clc;
close all;

rng(17, 'twister');

% Add shared functions to MATLAB path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));

%% SIMULATION PARAMETERS

L = 8;
Z = 16;

EbN0dB = -2:2:8;

numFrames = 200;
blocksPerFrame = 4;
maxIterations = 15;

%% 1. GENERATE SC-LDPC CODE

[HscRaw, scShifts, scDelays] = makeSCLDPC(L, Z);

[Hsc, Gsc, permutationSC, rankSC] = ...
    systematicizeParityCheck(full(HscRaw));

decoderSC = buildLDPCDecoder(Hsc);

%% 2. RUN PERFORMANCE SIMULATION

statsSC = simulateCodePerformance( ...
    'SC-LDPC', ...
    'ldpc', ...
    EbN0dB, ...
    numFrames, ...
    blocksPerFrame, ...
    Hsc, ...
    Gsc, ...
    decoderSC, ...
    maxIterations);

%% 3. PLOT PERFORMANCE

plotCodePerformance(statsSC);

%% 4. DISPLAY RESULTS

results = table( ...
    EbN0dB.', ...
    statsSC.BER.', ...
    statsSC.BLER.', ...
    statsSC.FER.', ...
    'VariableNames', ...
    {'EbN0_dB', 'BER', 'BLER', 'FER'});

disp(results);

%% END
