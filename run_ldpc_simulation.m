%% CHANNEL CODING MONTE CARLO SIMULATION

clear;
clc;
close all;

%addpath('functions');

rng(7);

%% 1. GENERATE HAMMING CODE

[Hham,Gham,~] = makeHammingMatrices(3);

kHam = size(Gham,1);

%% 2. GENERATE QC-LDPC CODE

[HqcRaw,~] = makeQCLDPC();

[Hldpc,Gldpc,~,~] = systematicizeParityCheck(HqcRaw);

kLDPC = size(Gldpc,1);

%% 3. INITIALIZE LDPC DECODER

ldpcDecoder = buildLDPCDecoder(Hldpc);

%% 4. MONTE CARLO PARAMETERS

EbN0dB = -2:2:10;

numFrames = 200;

numInfoBitsPerFrame = lcm(kHam,kLDPC)*2;

maxIterations = 20;

fprintf('\n========== MONTE CARLO SIMULATION ==========\n');

fprintf('Frames per SNR: %d\n',numFrames);

fprintf('Information bits per frame: %d\n', ...
    numInfoBitsPerFrame);

fprintf('Maximum LDPC iterations: %d\n',maxIterations);

%% 5. RUN SIMULATION

[berUncoded,berHamming,berLDPC] = ...
    runBERMonteCarlo(EbN0dB,numFrames, ...
    numInfoBitsPerFrame,maxIterations, ...
    Hham,Gham,Hldpc,Gldpc,ldpcDecoder);

%% 6. PLOT BER RESULTS

berUncodedPlot = berUncoded;
berHammingPlot = berHamming;
berLDPCPlot = berLDPC;

berUncodedPlot(berUncodedPlot==0) = NaN;
berHammingPlot(berHammingPlot==0) = NaN;
berLDPCPlot(berLDPCPlot==0) = NaN;

figure('Name','BER Comparison','Color','w');

semilogy(EbN0dB,berUncodedPlot,'-o','LineWidth',1.5);

hold on;

semilogy(EbN0dB,berHammingPlot,'-s','LineWidth',1.5);

%semilogy(EbN0dB,berLDPCPlot,'-d','LineWidth',1.5);

grid on;
grid minor;

xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');

title('Channel Coding Performance over BPSK-AWGN');

legend('Uncoded BPSK','Hamming (7,4)','QC-LDPC', ...
    'Location','southwest');

hold off;

%% 7. DISPLAY RESULTS

results = table(EbN0dB.',berUncoded.', ...
    berHamming.',berLDPC.', ...
    'VariableNames',{'EbN0_dB','UncodedBER', ...
    'HammingBER','QCLDPCBER'});

disp(results);

%% END OF SIMULATION
