%% HAMMING CODE DECODING DEMONSTRATION

clear;
clc;
close all;

rng(7);

% Add shared functions to MATLAB path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));

%% 1. GENERATE HAMMING MATRICES

mHam = 3;

[Hham, Gham] = makeHammingMatrices(mHam);

nHam = size(Hham, 2);
kHam = size(Gham, 1);

%% 2. GENERATE INFORMATION BLOCK

data = [0 1 1 0];

codeword = mod(data * Gham, 2);

fprintf('\n========== HAMMING DECODING ==========\n');

fprintf('Original data:\n');
disp(data);

fprintf('Encoded codeword:\n');
disp(codeword);

%% 3. SINGLE-BIT ERROR

singleError = zeros(1, nHam);
singleError(3) = 1;

receivedSingle = mod(codeword + singleError, 2);

[decodedSingle, correctedSingle, ...
    syndromeSingle, correctedPositionSingle] = ...
    decodeHammingBlock(receivedSingle, Hham);

fprintf('\n========== SINGLE-BIT ERROR ==========\n');

fprintf('Received word:\n');
disp(receivedSingle);

fprintf('Syndrome:\n');
disp(syndromeSingle.');

fprintf('Detected error position: %d\n', ...
    correctedPositionSingle);

fprintf('Corrected codeword:\n');
disp(correctedSingle);

fprintf('Decoded data:\n');
disp(decodedSingle);

fprintf('Decoding successful: %d\n', ...
    isequal(decodedSingle, data));

%% 4. DOUBLE-BIT ERROR

doubleError = zeros(1, nHam);
doubleError([2 5]) = 1;

receivedDouble = mod(codeword + doubleError, 2);

[decodedDouble, correctedDouble, ...
    syndromeDouble, correctedPositionDouble] = ...
    decodeHammingBlock(receivedDouble, Hham);

fprintf('\n========== DOUBLE-BIT ERROR ==========\n');

fprintf('Received word:\n');
disp(receivedDouble);

fprintf('Syndrome:\n');
disp(syndromeDouble.');

fprintf('Position selected by decoder: %d\n', ...
    correctedPositionDouble);

fprintf('Decoder output:\n');
disp(correctedDouble);

fprintf('Decoded data:\n');
disp(decodedDouble);

fprintf('Decoded data matches original: %d\n', ...
    isequal(decodedDouble, data));

%% END
