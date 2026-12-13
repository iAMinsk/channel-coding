%% CHANNEL CODING AND DECODING SIMULATION
% Hamming codes, QC-LDPC codes, BPSK and AWGN
%
% Based on Digital Communications Laboratory - Experiment 7
%
% Systems:
%   1. Uncoded BPSK
%   2. Hamming (7,4)
%   3. QC-LDPC
%
% The code uses binary arithmetic over GF(2).

clear;
clc;
close all;

rng(7);                   % Reproducible simulations

%% ============================================================
%  PART 1 - HAMMING CODE GENERATION
%  ============================================================

mHam = 3;

[Hham, Gham, Pham] = makeHammingMatrices(mHam);

nHam = size(Hham,2);
kHam = size(Gham,1);

Rham = kHam/nHam;

fprintf('\n========== HAMMING CODE ==========\n');

fprintf('Code: Hamming (%d,%d)\n', nHam, kHam);
fprintf('Code rate: %.4f\n', Rham);

fprintf('\nP matrix:\n');
disp(Pham);

fprintf('Generator matrix G:\n');
disp(Gham);

fprintf('Parity-check matrix H:\n');
disp(Hham);

% Verify the fundamental parity-check property:
% H*G' = 0 over GF(2).

assert(~any(any(mod(Hham*Gham.',2))));

%% DISPLAY HAMMING MATRICES


figure('Name','Hamming Matrices','Color','w');

tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

nexttile;
plotBinaryMatrix(Pham,'Matrix P');

nexttile;
plotBinaryMatrix(Gham,'Generator Matrix G',kHam);

nexttile;
plotBinaryMatrix(Hham,'Parity-Check Matrix H',kHam);

sgtitle('Hamming (7,4) Code Matrices');


%% ============================================================
%  PART 2 - HAMMING ENCODING AND SYNDROME DECODING
%  ============================================================

% Example data from the laboratory exercise

dataExample = [0 1 1 0];

% Encode the message

codeExample = mod(dataExample*Gham,2);

fprintf('\n========== HAMMING ENCODING ==========\n');

fprintf('Original data:\n');
disp(dataExample);

fprintf('Encoded codeword:\n');
disp(codeExample);

% ------------------------------------------------------------
% Single-bit error demonstration
% ------------------------------------------------------------

singleError = zeros(1,nHam);

singleError(3) = 1;

receivedSingle = mod(codeExample + singleError,2);

[decodedSingle, correctedSingle, syndromeSingle, ...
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

% ------------------------------------------------------------
% Double-bit error demonstration
% ------------------------------------------------------------

doubleError = zeros(1,nHam);

doubleError([2 5]) = 1;

receivedDouble = mod(codeExample + doubleError,2);

[decodedDouble, correctedDouble, syndromeDouble, ...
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


%% ============================================================
%  PART 3 - QC-LDPC CODE GENERATION
%  ============================================================

[HqcRaw, qcBase] = makeQCLDPC();

% Convert the parity-check matrix into systematic form.
% This also determines the actual rank over GF(2).

[Hldpc, Gldpc, ldpcPermutation, rankLDPC] = ...
    systematicizeParityCheck(HqcRaw);

nLDPC = size(Hldpc,2);
kLDPC = size(Gldpc,1);

Rldpc = kLDPC/nLDPC;

fprintf('\n========== QC-LDPC CODE ==========\n');

fprintf('Base matrix:\n');
disp(qcBase);

fprintf('Lift size: 16\n');

fprintf('Parity-check matrix dimensions: %d x %d\n', ...
    size(Hldpc,1),size(Hldpc,2));

fprintf('Rank of H over GF(2): %d\n',rankLDPC);

fprintf('Number of information bits: %d\n',kLDPC);

fprintf('Number of code bits: %d\n',nLDPC);

fprintf('Code rate: %.4f\n',Rldpc);

% Verify H*G' = 0

assert(~any(any(mod(Hldpc*Gldpc.',2))));

% Verify regularity of the original QC matrix

assert(all(sum(HqcRaw,1)==3));
assert(all(sum(HqcRaw,2)==6));

% Plot the QC-LDPC matrix

figure;

spy(HqcRaw);

title('QC-LDPC Parity-Check Matrix');

xlabel('Codeword bit');
ylabel('Parity-check equation');

% Visualize the base matrix


%% DISPLAY QC-LDPC MATRICES

figure('Name','QC-LDPC Structure','Color','w');


title('Expanded QC-LDPC Matrix H');

xlabel('Column');
ylabel('Row');


showQCBlockMatrix(qcBase);

sgtitle('QC-LDPC Construction Using Circulant Matrices');



%% ============================================================
%  PART 4 - LDPC SYNDROME-BASED ERROR DETECTION
%  ============================================================

% Generate a random information block

ldpcDataExample = randi([0 1],1,kLDPC);

% Encode

ldpcCodeExample = mod(ldpcDataExample*Gldpc,2);

% Introduce two errors

ldpcError = zeros(1,nLDPC);

ldpcError([3 17]) = 1;

ldpcReceived = mod(ldpcCodeExample + ldpcError,2);

% Calculate syndrome

ldpcSyndrome = mod(Hldpc*ldpcReceived.',2);

fprintf('\n========== LDPC ERROR DETECTION ==========\n');

fprintf('Number of introduced errors: %d\n',sum(ldpcError));

fprintf('Syndrome weight: %d\n',sum(ldpcSyndrome));

if any(ldpcSyndrome)
    fprintf('Error detected: received word violates parity checks.\n');
else
    fprintf('No parity-check violation detected.\n');
end


%% ============================================================
%  PART 5 - LDPC SUM-PRODUCT DECODER INITIALIZATION
%  ============================================================

% Construct Tanner graph edge lists once.
% They are reused throughout the Monte Carlo simulation.

ldpcDecoder = buildLDPCDecoder(Hldpc);


%% ============================================================
%  PART 6 - MONTE CARLO BER SIMULATION
%  ============================================================

% Eb/N0 range in dB

EbN0dB = -2:2:10;

% Simulation parameters

numFrames = 200;

% Both code rates are handled using a common information sequence.
% Choose a number divisible by both kHam and kLDPC.

numInfoBitsPerFrame = lcm(kHam,kLDPC)*2;

maxIterations = 20;

fprintf('\n========== MONTE CARLO SIMULATION ==========\n');

fprintf('Frames per Eb/N0 point: %d\n',numFrames);

fprintf('Information bits per frame: %d\n',numInfoBitsPerFrame);

fprintf('LDPC maximum iterations: %d\n',maxIterations);

% Run simulations

[berUncoded,berHamming,berLDPC] = ...
    runBERMonteCarlo(EbN0dB,numFrames, ...
    numInfoBitsPerFrame,maxIterations, ...
    Hham,Gham,Hldpc,Gldpc,ldpcDecoder);

%% ============================================================
%  PART 7 - BER COMPARISON
%  ============================================================

% Zero observed errors are represented as NaN on a logarithmic plot.
% They do not mean that the actual BER is zero.

berUncodedPlot = berUncoded;
berHammingPlot = berHamming;
berLDPCPlot = berLDPC;

berUncodedPlot(berUncodedPlot==0) = NaN;
berHammingPlot(berHammingPlot==0) = NaN;
berLDPCPlot(berLDPCPlot==0) = NaN;

figure;

semilogy(EbN0dB,berUncodedPlot,'-o', ...
    'LineWidth',1.5);

hold on;

semilogy(EbN0dB,berHammingPlot,'-s', ...
    'LineWidth',1.5);

semilogy(EbN0dB,berLDPCPlot,'-d', ...
    'LineWidth',1.5);

grid on;
grid minor;

xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate (BER)');

title('Channel Coding Performance over BPSK-AWGN');

legend('Uncoded BPSK', ...
       'Hamming (7,4)', ...
       'QC-LDPC', ...
       'Location','southwest');

hold off;

% Display numerical results

results = table(EbN0dB.',berUncoded.', ...
    berHamming.',berLDPC.', ...
    'VariableNames',{'EbN0_dB','UncodedBER', ...
    'HammingBER','QCLDPCBER'});

disp(results);


%% ============================================================
%  LOCAL FUNCTIONS
%  ============================================================


%% HAMMING MATRIX GENERATION



function [H,G,P] = makeHammingMatrices(m)

    n = 2^m - 1;
    k = n - m;

    % Generate all nonzero binary m-tuples
    allTuples = dec2bin((2^m-1):-1:1,m)-'0';

    % Keep only tuples with Hamming weight >= 2
    weights = sum(allTuples,2);
    P = allTuples(weights>=2,:);

    % Systematic generator matrix
    G = [eye(k), P];

    % Parity-check matrix
    H = [P.', eye(m)];

    % Verify dimensions and orthogonality
    assert(isequal(size(P),[k,m]));
    assert(isequal(size(G),[k,n]));
    assert(isequal(size(H),[m,n]));
    assert(~any(any(mod(H*G.',2))));

end

%% HAMMING SYNDROME DECODER

function [decodedData,correctedWord,syndrome,correctedIndex] = ...
    decodeHammingBlock(receivedWord,H)

    receivedWord = mod(double(receivedWord(:).'),2);

    [m,n] = size(H);

    k = n-m;

    % Syndrome calculation

    syndrome = mod(H*receivedWord.',2);

    correctedWord = receivedWord;

    correctedIndex = [];

    % Zero syndrome means that all parity checks are satisfied.

    if any(syndrome)

        % Search for a column of H equal to the syndrome.

        matches = all(H==repmat(syndrome,1,n),1);

        idx = find(matches,1,'first');

        if ~isempty(idx)

            % Flip the erroneous bit.

            correctedWord(idx) = 1-correctedWord(idx);

            correctedIndex = idx;

        end

    end

    % Extract systematic information bits

    decodedData = correctedWord(1:k);

end


%% QC-LDPC GENERATION

function [H,shifts] = makeQCLDPC()

    % Expansion factor

    Z = 16;

    % Each entry represents the cyclic shift of a
    % Z-by-Z identity matrix.
    %
    % This shift table is designed for Z = 16.

    shifts = [
        11 10  6  2  8 12
        13  4 12  1 15 15
        10  4 11  4  9  5
    ];

    [mb,nb] = size(shifts);

    H = zeros(mb*Z,nb*Z);

    I = eye(Z);

    for i = 1:mb

        rows = (i-1)*Z + (1:Z);

        for j = 1:nb

            cols = (j-1)*Z + (1:Z);

            shift = shifts(i,j);

            % Construct a circulant permutation matrix

            H(rows,cols) = circshift(I,[0 shift]);

        end

    end

    % Check regularity

    assert(all(sum(H,1)==3));
    assert(all(sum(H,2)==6));

    % Check the QC shift condition for absence of 4-cycles

    if qcHasFourCycles(shifts,Z)
        error('The selected QC shifts produce a 4-cycle.');
    end

end


%% QC FOUR-CYCLE CHECK

function result = qcHasFourCycles(S,Z)

    [m,n] = size(S);

    result = false;

    for r1 = 1:m-1

        for r2 = r1+1:m

            for c1 = 1:n-1

                for c2 = c1+1:n

                    delta = S(r1,c1)-S(r1,c2) ...
                          -S(r2,c1)+S(r2,c2);

                    if mod(delta,Z)==0

                        result = true;

                        return;

                    end

                end

            end

        end

    end

end


%% SYSTEMATIC GENERATOR MATRIX FOR LDPC

function [Hsys,Gsys,permSys,r] = ...
    systematicizeParityCheck(H)

    % Gaussian elimination over GF(2), with column pivoting.
    %
    % The function supports rank-deficient H matrices too.
    %
    % The final systematic parity-check structure is:
    %
    %       Hsys ~ [ A  I ]
    %
    % and the generator matrix is:
    %
    %       Gsys = [ I  A' ]

    B = logical(mod(H,2));

    [m,n] = size(B);

    colPerm = 1:n;

    r = 0;

    for p = 1:min(m,n)

        % Find the next nonzero pivot

        [rr,cc] = find(B(p:m,p:n),1,'first');

        if isempty(rr)
            break;
        end

        rr = rr+p-1;
        cc = cc+p-1;

        % Exchange rows

        if rr ~= p

            B([p rr],:) = B([rr p],:);

        end

        % Exchange columns and update permutation

        if cc ~= p

            B(:,[p cc]) = B(:,[cc p]);

            colPerm([p cc]) = colPerm([cc p]);

        end

        % Eliminate pivot column over GF(2)

        for i = 1:m

            if i~=p && B(i,p)

                B(i,:) = xor(B(i,:),B(p,:));

            end

        end

        r = r+1;

    end

    % Actual number of independent parity checks

    k = n-r;

    % Reorder columns so that information bits are first

    permSys = [colPerm(r+1:end),colPerm(1:r)];

    % Obtain A from the reduced matrix

    A = double(B(1:r,r+1:n));

    % Systematic parity-check matrix in the new bit ordering

    Hsys = H(:,permSys);

    % Systematic generator matrix

    Gsys = [eye(k),A.'];

    % Verification

    if any(any(mod(Hsys*Gsys.',2)))

        error('Invalid LDPC generator matrix.');

    end

end


%% BUILD LDPC TANNER GRAPH EDGE LISTS

function decoder = buildLDPCDecoder(H)

    [checkIndex,varIndex] = find(H);

    numEdges = length(checkIndex);

    checkEdges = cell(size(H,1),1);

    varEdges = cell(size(H,2),1);

    for e = 1:numEdges

        i = checkIndex(e);

        j = varIndex(e);

        checkEdges{i} = [checkEdges{i},e];

        varEdges{j} = [varEdges{j},e];

    end

    decoder.checkEdges = checkEdges;

    decoder.varEdges = varEdges;

    decoder.edgeVars = varIndex;

end


%% LDPC SUM-PRODUCT DECODER

function [decodedWord,converged,iterations] = ...
    ldpcBPDecode(channelLLR,H,decoder,maxIterations)

    % channelLLR > 0 favors bit 0
    % channelLLR < 0 favors bit 1

    Lch = channelLLR(:);

    numVars = size(H,2);

    numEdges = length(decoder.edgeVars);

    % Variable-to-check messages

    q = Lch(decoder.edgeVars);

    % Check-to-variable messages

    rMsg = zeros(numEdges,1);

    converged = false;

    for iter = 1:maxIterations

        %% CHECK NODE UPDATE

        for i = 1:length(decoder.checkEdges)

            idx = decoder.checkEdges{i};

            t = tanh(q(idx)/2);

            for a = 1:length(idx)

                other = [1:a-1, a+1:length(idx)];

                productValue = prod(t(other));

                % Numerical stability

                productValue = max(min(productValue,1-1e-12), ...
                    -1+1e-12);

                rMsg(idx(a)) = 2*atanh(productValue);

            end

        end


        %% VARIABLE NODE UPDATE

        posterior = Lch;

        for j = 1:numVars

            idx = decoder.varEdges{j};

            if ~isempty(idx)

                posterior(j) = Lch(j)+sum(rMsg(idx));

                % Extrinsic information:
                % subtract the incoming check message of this edge.

                q(idx) = posterior(j)-rMsg(idx);

            end

        end


        %% HARD DECISION

        decodedWord = double(posterior<0).';

        %% SYNDROME CHECK

        syndrome = mod(H*decodedWord.',2);

        iterations = iter;

        if ~any(syndrome)

            converged = true;

            return;

        end

    end

end


%% MONTE CARLO SIMULATION

function [berUncoded,berHamming,berLDPC] = ...
    runBERMonteCarlo(EbN0dB,numFrames,numInfoBitsPerFrame, ...
    maxIterations,Hham,Gham,Hldpc,Gldpc,decoder)

    kHam = size(Gham,1);

    nHam = size(Gham,2);

    RHam = kHam/nHam;

    kLDPC = size(Gldpc,1);

    nLDPC = size(Gldpc,2);

    RLDPC = kLDPC/nLDPC;

    % Ensure complete code blocks.

    if mod(numInfoBitsPerFrame,kHam)~=0 || ...
       mod(numInfoBitsPerFrame,kLDPC)~=0

        error('Information bits per frame must be divisible by both code dimensions.');

    end

    berUncoded = zeros(size(EbN0dB));

    berHamming = zeros(size(EbN0dB));

    berLDPC = zeros(size(EbN0dB));

    totalBits = numFrames*numInfoBitsPerFrame;

    for snrIndex = 1:length(EbN0dB)

        gammaB = 10^(EbN0dB(snrIndex)/10);

        % The laboratory uses unit-variance Gaussian noise.
        %
        % Therefore SNR_num = 2*Eb/N0.
        %
        % For a code with rate R:
        % SNR_coded = R*SNR_num.

        alphaUncoded = sqrt(2*gammaB);

        alphaHam = sqrt(2*RHam*gammaB);

        alphaLDPC = sqrt(2*RLDPC*gammaB);

        errorsUncoded = 0;

        errorsHamming = 0;

        errorsLDPC = 0;

        for frame = 1:numFrames

            %% COMMON INFORMATION SEQUENCE

            data = randi([0 1],1,numInfoBitsPerFrame);


            %% UNCoded BPSK

            % Mapping:
            % 0 -> +1
            % 1 -> -1

            txUncoded = 1-2*data;

            rxUncoded = alphaUncoded*txUncoded ...
                + randn(size(txUncoded));

            decodedUncoded = double(rxUncoded<0);

            errorsUncoded = errorsUncoded ...
                + sum(decodedUncoded~=data);


            %% HAMMING ENCODING

            dataHamBlocks = reshape(data,kHam,[]).';

            codeHamBlocks = mod(dataHamBlocks*Gham,2);

            txHam = reshape(codeHamBlocks.',1,[]);

            % BPSK modulation and AWGN channel

            txSymbolsHam = 1-2*txHam;

            rxSymbolsHam = alphaHam*txSymbolsHam ...
                + randn(size(txSymbolsHam));

            % Hard-decision detection

            rxBitsHam = double(rxSymbolsHam<0);

            rxHamBlocks = reshape(rxBitsHam,nHam,[]).';

            % Syndrome decoding

            decodedHamBlocks = zeros(size(dataHamBlocks));

            for b = 1:size(rxHamBlocks,1)

                decodedHamBlocks(b,:) = ...
                    decodeHammingBlock(rxHamBlocks(b,:),Hham);

            end

            decodedHamming = reshape(decodedHamBlocks.',1,[]);

            errorsHamming = errorsHamming ...
                + sum(decodedHamming~=data);


            %% LDPC ENCODING

            dataLDPCBlocks = reshape(data,kLDPC,[]).';

            codeLDPCBlocks = mod(dataLDPCBlocks*Gldpc,2);

            txLDPC = reshape(codeLDPCBlocks.',1,[]);

            % BPSK modulation and AWGN channel

            txSymbolsLDPC = 1-2*txLDPC;

            rxSymbolsLDPC = alphaLDPC*txSymbolsLDPC ...
                + randn(size(txSymbolsLDPC));

            % Channel log-likelihood ratios
            %
            % Noise variance = 1
            %
            % LLR = log(P(y|0)/P(y|1)) = 2*alpha*y

            channelLLR = 2*alphaLDPC*rxSymbolsLDPC;

            llrBlocks = reshape(channelLLR,nLDPC,[]).';

            % Iterative sum-product decoding

            decodedLDPCBlocks = zeros(size(codeLDPCBlocks));

            for b = 1:size(llrBlocks,1)

                decodedLDPCBlocks(b,:) = ...
                    ldpcBPDecode(llrBlocks(b,:),Hldpc, ...
                    decoder,maxIterations);

            end

            % Information bits are in the first kLDPC positions.

            decodedLDPC = ...
                reshape(decodedLDPCBlocks(:,1:kLDPC).',1,[]);

            errorsLDPC = errorsLDPC ...
                + sum(decodedLDPC~=data);

        end

        %% BER CALCULATION

        berUncoded(snrIndex) = errorsUncoded/totalBits;

        berHamming(snrIndex) = errorsHamming/totalBits;

        berLDPC(snrIndex) = errorsLDPC/totalBits;

        %% DISPLAY RESULTS

        fprintf('\nEb/N0 = %+5.1f dB\n',EbN0dB(snrIndex));

        fprintf('Uncoded BER : %.6e\n',berUncoded(snrIndex));

        fprintf('Hamming BER : %.6e\n',berHamming(snrIndex));

        fprintf('QC-LDPC BER : %.6e\n',berLDPC(snrIndex));

    end

end



%% DISPLAY BINARY MATRIX


function plotBinaryMatrix(M,matrixTitle,splitColumn)

    if nargin < 3
        splitColumn = [];
    end

    [rows,cols] = size(M);

    hold on;

    % Draw white cells with black boundaries and binary values
    for i = 1:rows

        for j = 1:cols

            rectangle('Position',[j-0.5,i-0.5,1,1], ...
                'FaceColor','w', ...
                'EdgeColor','k', ...
                'LineWidth',0.8);

            text(j,i,num2str(M(i,j)), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'Color','black', ...
                'FontSize',10);

        end

    end

    % Separate systematic and parity sections when requested
    if ~isempty(splitColumn)

        plot([splitColumn+0.5 splitColumn+0.5], ...
             [0.5 rows+0.5],'k-', ...
             'LineWidth',2);

    end

    xlim([0.5 cols+0.5]);
    ylim([0.5 rows+0.5]);

    set(gca,'YDir','reverse', ...
        'XTick',1:cols, ...
        'YTick',1:rows, ...
        'Color','w', ...
        'Box','on', ...
        'TickLength',[0 0]);

    axis equal;

    title(matrixTitle);
    xlabel('Columns');
    ylabel('Rows');

    hold off;

end




%% DISPLAY QC-LDPC BLOCK MATRIX


%% DISPLAY QC-LDPC BLOCK MATRIX

function showQCBlockMatrix(base)

    [rows,cols] = size(base);

    % White background
    imagesc(ones(rows,cols));

    colormap(gca,gray(2));
    clim([0 1]);

    axis equal tight;

    title('QC-LDPC Circulant Block Representation');

    xlabel('Block Column');
    ylabel('Block Row');

    xticks(1:cols);
    yticks(1:rows);

    hold on;

    % Draw block boundaries and labels
    for i = 1:rows

        for j = 1:cols

            shift = base(i,j);

            rectangle('Position',[j-0.5,i-0.5,1,1], ...
                'EdgeColor','black','LineWidth',1);

            text(j,i,sprintf('I_{%d}',shift), ...
                'Interpreter','tex', ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontSize',12, ...
                'FontWeight','bold', ...
                'Color','black');

        end

    end

    hold off;

end
