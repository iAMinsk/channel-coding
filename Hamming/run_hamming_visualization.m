%% HAMMING CODE VISUALIZATION

clear;
clc;
close all;

rng(7);

% Add shared functions to MATLAB path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));

%% 1. GENERATE HAMMING MATRICES

mHam = 3;

[Hham, Gham, Pham] = makeHammingMatrices(mHam);

nHam = size(Hham, 2);
kHam = size(Gham, 1);

fprintf('\n========== HAMMING CODE ==========\n');
fprintf('Code: Hamming (%d,%d)\n', nHam, kHam);
fprintf('Code rate: %.4f\n', kHam/nHam);

assert(~any(any(mod(Hham * Gham.', 2))));

%% 2. DISPLAY P, G AND H MATRICES

figure('Name', 'Hamming Matrices', 'Color', 'w');

tiledlayout(1, 3, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

nexttile;
plotBinaryMatrix(Pham, 'Matrix P');

nexttile;
plotBinaryMatrix(Gham, 'Generator Matrix G', kHam);

nexttile;
plotBinaryMatrix(Hham, 'Parity-Check Matrix H', kHam);

sgtitle('Hamming (7,4) Code Matrices');

%% 3. DISPLAY TANNER GRAPH

[variableNodes, checkNodes] = ...
    plotTannerGraph(Hham, 'full');

fprintf('\nTanner graph information:\n');
fprintf('Variable nodes: %d\n', numel(variableNodes));
fprintf('Check nodes: %d\n', numel(checkNodes));

%% END
