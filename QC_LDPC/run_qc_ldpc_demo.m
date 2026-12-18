 %% QC-LDPC CODE DEMONSTRATION

clear;
clc;
close all;


rng(7);

% functions path
projectRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(projectRoot, 'functions')));



%% 1. GENERATE QC-LDPC MATRIX

K = 96/4;
N = 192/4;

rowWeight = 6;
colWeight = 3;

minGirth = 6;

[HqcRaw,qcBase] = makeQCLDPC( ...
    K,N,rowWeight,colWeight,minGirth);


%% 2. SYSTEMATIC FORM

[Hldpc,Gldpc,ldpcPermutation,rankLDPC] = ...
    systematicizeParityCheck(HqcRaw);

nLDPC = size(Hldpc,2);
kLDPC = size(Gldpc,1);

Rldpc = kLDPC/nLDPC;

fprintf('\n========== QC-LDPC CODE ==========\n');

fprintf('Lift size: 16\n');

fprintf('H dimensions: %d x %d\n', ...
    size(Hldpc,1),size(Hldpc,2));

fprintf('Rank: %d\n',rankLDPC);

fprintf('Information bits: %d\n',kLDPC);

fprintf('Codeword length: %d\n',nLDPC);

fprintf('Code rate: %.4f\n',Rldpc);

assert(~any(any(mod(Hldpc*Gldpc.',2))));

assert(all(sum(HqcRaw,1)==3));
assert(all(sum(HqcRaw,2)==6));

%% 3. DISPLAY EXPANDED PARITY-CHECK MATRIX

figure('Name','QC-LDPC Parity Check Matrix','Color','w');

spy(HqcRaw);

title('QC-LDPC Parity-Check Matrix');

xlabel('Codeword bit');
ylabel('Parity-check equation');

%% 4. DISPLAY CIRCULANT BLOCK STRUCTURE

figure('Name','QC-LDPC Block Structure','Color','w');

showQCBlockMatrix(qcBase);

sgtitle('QC-LDPC Construction Using Circulant Matrices');

%% 5. ERROR DETECTION

ldpcDataExample = randi([0 1],1,kLDPC);

ldpcCodeExample = mod(ldpcDataExample*Gldpc,2);

ldpcError = zeros(1,nLDPC);
ldpcError([3 17]) = 1;

ldpcReceived = mod(ldpcCodeExample+ldpcError,2);

ldpcSyndrome = mod(Hldpc*ldpcReceived.',2);

fprintf('\n========== LDPC ERROR DETECTION ==========\n');

fprintf('Introduced errors: %d\n',sum(ldpcError));

fprintf('Syndrome weight: %d\n',sum(ldpcSyndrome));

if any(ldpcSyndrome)
    fprintf('Error detected: parity checks are violated.\n');
else
    fprintf('No parity-check violation detected.\n');
end

%% 6. INITIALIZE LDPC DECODER

ldpcDecoder = buildLDPCDecoder(Hldpc);

fprintf('\nTanner graph decoder initialized.\n');

fprintf('Number of variable nodes: %d\n',nLDPC);

fprintf('Number of check nodes: %d\n',size(Hldpc,1));

%% END OF QC-LDPC DEMONSTRATION
