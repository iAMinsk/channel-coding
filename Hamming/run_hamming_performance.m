%% HAMMING CODE PERFORMANCE SIMULATION

clear;
clc;
close all;

rng(17, 'twister');

% Add shared functions to MATLAB path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));

%% SIMULATION PARAMETERS

EbN0dB = -2:2:8;

numFrames = 200;
blocksPerFrame = 4;

%% 1. GENERATE HAMMING CODE

mHam = 3;

[Hham, Gham] = makeHammingMatrices(mHam);

%% 2. RUN PERFORMANCE SIMULATION

statsHamming = simulateCodePerformance( ...
    'Hamming (7,4)', ...
    'hamming', ...
    EbN0dB, ...
    numFrames, ...
    blocksPerFrame, ...
    Hham, ...
    Gham, ...
    [], ...
    1);

%% 3. PLOT PERFORMANCE

plotCodePerformance(statsHamming);

%% 4. DISPLAY RESULTS

results = table( ...
    EbN0dB.', ...
    statsHamming.BER.', ...
    statsHamming.BLER.', ...
    statsHamming.FER.', ...
    'VariableNames', ...
    {'EbN0_dB', 'BER', 'BLER', 'FER'});

disp(results);

%% END
