%% HAMMING CODE DEMONSTRATION
% Matrix generation, encoding and syndrome decoding

clear;
clc;
close all;

%addpath('functions');

rng(7);


% functions path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));


%% 1. GENERATE HAMMING MATRICES

mHam = 3;

[Hham,Gham,Pham] = makeHammingMatrices(mHam);

nHam = size(Hham,2);
kHam = size(Gham,1);

Rham = kHam/nHam;

fprintf('\n========== HAMMING CODE ==========\n');

fprintf('Code: Hamming (%d,%d)\n',nHam,kHam);
fprintf('Code rate: %.4f\n',Rham);

assert(~any(any(mod(Hham*Gham.',2))));

%% 2. DISPLAY MATRICES

figure('Name','Hamming Matrices','Color','w');

tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

nexttile;
plotBinaryMatrix(Pham,'Matrix P');

nexttile;
plotBinaryMatrix(Gham,'Generator Matrix G',kHam);

nexttile;
plotBinaryMatrix(Hham,'Parity-Check Matrix H',kHam);

sgtitle('Hamming (7,4) Code Matrices');

%% 3. ENCODING

dataExample = [0 1 1 0];

codeExample = mod(dataExample*Gham,2);

fprintf('\n========== ENCODING ==========\n');

fprintf('Original data:\n');
disp(dataExample);

fprintf('Encoded codeword:\n');
disp(codeExample);

%% 4. SINGLE-BIT ERROR

singleError = zeros(1,nHam);
singleError(3) = 1;

receivedSingle = mod(codeExample+singleError,2);

[decodedSingle,correctedSingle,syndromeSingle, ...
    correctedPositionSingle] = ...
    decodeHammingBlock(receivedSingle,Hham);

fprintf('\n========== SINGLE-BIT ERROR ==========\n');

fprintf('Received codeword:\n');
disp(receivedSingle);

fprintf('Syndrome:\n');
disp(syndromeSingle.');

fprintf('Detected error position: %d\n',correctedPositionSingle);

fprintf('Corrected codeword:\n');
disp(correctedSingle);

fprintf('Decoded data:\n');
disp(decodedSingle);

%% 5. DOUBLE-BIT ERROR

doubleError = zeros(1,nHam);
doubleError([2 5]) = 1;

receivedDouble = mod(codeExample+doubleError,2);

[decodedDouble,correctedDouble,syndromeDouble, ...
    correctedPositionDouble] = ...
    decodeHammingBlock(receivedDouble,Hham);

fprintf('\n========== DOUBLE-BIT ERROR ==========\n');

fprintf('Received codeword:\n');
disp(receivedDouble);

fprintf('Syndrome:\n');
disp(syndromeDouble.');

fprintf('Position selected by decoder: %d\n',correctedPositionDouble);

fprintf('Decoder output:\n');
disp(correctedDouble);

fprintf('Decoded data:\n');
disp(decodedDouble);

%% END OF HAMMING DEMONSTRATION
