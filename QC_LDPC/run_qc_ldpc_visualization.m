
%% QC-LDPC CONSTRUCTION AND VISUALIZATION

clear;
clc;
close all;

rng(7);

% Add shared functions to MATLAB path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));

%% 1. GENERATE QC-LDPC MATRIX

K = 96;
N = 192;

rowWeight = 6;
colWeight = 3;

minGirth = 10;

[HqcRaw,qcBase] = makeQCLDPC( ...
    K,N,rowWeight,colWeight,minGirth);

%% 2. SYSTEMATIC FORM

[Hqc, Gqc, permutationQC, rankQC] = ...
    systematicizeParityCheck(HqcRaw);

nQC = size(Hqc, 2);
kQC = size(Gqc, 1);

RQC = kQC/nQC;

fprintf('\n========== QC-LDPC CODE ==========\n');

fprintf('Lifting factor: 16\n');
fprintf('H dimensions: %d x %d\n', size(Hqc, 1), size(Hqc, 2));
fprintf('Rank: %d\n', rankQC);
fprintf('Information bits: %d\n', kQC);
fprintf('Codeword length: %d\n', nQC);
fprintf('Code rate: %.4f\n', RQC);

assert(~any(any(mod(Hqc * Gqc.', 2))));

%% 3. EXPANDED PARITY-CHECK MATRIX

figure('Name', 'QC-LDPC Parity-Check Matrix', ...
    'Color', 'w');

spy(HqcRaw);

title('QC-LDPC Expanded Parity-Check Matrix');
xlabel('Variable-node index');
ylabel('Check-node index');

%% 4. QC BLOCK STRUCTURE

figure('Name', 'QC-LDPC Block Structure', ...
    'Color', 'w');

showQCBlockMatrix(qcBase);

sgtitle('QC-LDPC Circulant Block Structure');

%% 5. TANNER GRAPH

[variableNodes, checkNodes] = ...
    plotTannerGraph(Hqc, 'full');

fprintf('\nTanner graph information:\n');
fprintf('Variable nodes: %d\n', numel(variableNodes));
fprintf('Check nodes: %d\n', numel(checkNodes));

%% END
