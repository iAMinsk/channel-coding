%% SC-LDPC CONSTRUCTION AND VISUALIZATION

clear;
clc;
close all;

rng(25, 'twister');

% Add shared functions to MATLAB path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));

%% SC-LDPC PARAMETERS

L = 8;
Z = 16;

%% 1. GENERATE SC-LDPC MATRIX

[HscRaw, scShifts, scDelays] = makeSCLDPC(L, Z);

%% 2. SYSTEMATIC FORM

[Hsc, Gsc, permutationSC, rankSC] = ...
    systematicizeParityCheck(full(HscRaw));

nSC = size(Hsc, 2);
kSC = size(Gsc, 1);

RSC = kSC/nSC;

fprintf('\n========== SC-LDPC CODE ==========\n');

fprintf('Spatial sections: %d\n', L);
fprintf('Lifting factor: %d\n', Z);
fprintf('H dimensions: %d x %d\n', size(Hsc, 1), size(Hsc, 2));
fprintf('Rank: %d\n', rankSC);
fprintf('Information bits: %d\n', kSC);
fprintf('Codeword length: %d\n', nSC);
fprintf('Code rate: %.4f\n', RSC);

assert(~any(any(mod(Hsc * Gsc.', 2))));

%% 3. EXPANDED PARITY-CHECK MATRIX

figure('Name', 'SC-LDPC Parity-Check Matrix', ...
    'Color', 'w');

spy(HscRaw);

title('SC-LDPC Expanded Parity-Check Matrix');
xlabel('Variable-node index');
ylabel('Check-node index');


%% SC-LDPC block visualization

figure('Name','SC-LDPC Expanded Matrix','Color','w');
spy(HscRaw);
title('SC-LDPC Expanded Parity-Check Matrix');

showSCBlockMatrix(scShifts,scDelays,L,Z);



%% 4. TANNER GRAPH

% A local graph is more readable for the large SC-LDPC matrix.

[variableNodes, checkNodes] = ...
    plotTannerGraph(Hsc, 'full');

fprintf('\nTanner graph information:\n');
fprintf('Variable nodes: %d\n', numel(variableNodes));
fprintf('Check nodes: %d\n', numel(checkNodes));

%% END
