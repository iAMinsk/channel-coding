
function stats = simulateCodePerformance( ...
    codeName,decoderType,EbN0dB,numFrames,blocksPerFrame, ...
    H,G,decoder,maxIterations)

% Simulate BER, BLER and FER for one binary block code.
%
% Supported decoderType:
%   'hamming' : hard-decision Hamming decoder
%   'ldpc'    : soft-decision LDPC belief propagation
%
% One frame contains blocksPerFrame independent codewords.
%
% Channel:
%   BPSK + AWGN
% Noise variance = 1
%
% Eb/N0 normalization uses the actual code rate.

    decoderType = lower(char(decoderType));

    EbN0dB = EbN0dB(:).';

    [numChecks,n] = size(H);

    [k,nG] = size(G);

    if nG ~= n
        error('H and G have incompatible dimensions.');
    end

    if any(any(mod(H*G.',2)))
        error('H*G'' must equal zero over GF(2).');
    end

    if ~any(strcmp(decoderType,{'hamming','ldpc'}))
        error('decoderType must be hamming or ldpc.');
    end

    if strcmp(decoderType,'ldpc') && isempty(decoder)
        error('An LDPC decoder structure is required.');
    end

    if ~isscalar(numFrames) || numFrames < 1 || ...
            numFrames ~= fix(numFrames)

        error('numFrames must be a positive integer.');

    end

    if ~isscalar(blocksPerFrame) || blocksPerFrame < 1 || ...
            blocksPerFrame ~= fix(blocksPerFrame)

        error('blocksPerFrame must be a positive integer.');

    end

    if ~isscalar(maxIterations) || maxIterations < 1 || ...
            maxIterations ~= fix(maxIterations)

        error('maxIterations must be a positive integer.');

    end

    R = k/n;

    numSNR = numel(EbN0dB);

    %% RESULT STRUCTURE

    stats.name = codeName;

    stats.codeType = decoderType;

    stats.n = n;

    stats.k = k;

    stats.rate = R;

    stats.EbN0dB = EbN0dB;

    stats.BER = zeros(1,numSNR);

    stats.BLER = zeros(1,numSNR);

    stats.FER = zeros(1,numSNR);

    stats.numFrames = numFrames;

    stats.blocksPerFrame = blocksPerFrame;

    %% MONTE CARLO SIMULATION

    for snrIndex = 1:numSNR

        gammaB = 10^(EbN0dB(snrIndex)/10);

        % BPSK amplitude for unit-variance AWGN
        alpha = sqrt(2*R*gammaB);

        bitErrors = 0;

        blockErrors = 0;

        frameErrors = 0;

        %% FRAME LOOP

        for frame = 1:numFrames

            frameHasError = false;

            %% CODEWORD LOOP

            for block = 1:blocksPerFrame

                %% RANDOM INFORMATION BLOCK

                data = randi([0 1],1,k);

                %% ENCODING

                codeword = mod(data*G,2);

                %% BPSK MODULATION

                txSymbols = 1-2*codeword;

                %% AWGN CHANNEL

                rxSymbols = alpha*txSymbols + ...
                    randn(1,n);

                %% DECODING

                if strcmp(decoderType,'hamming')

                    % Hard-decision demodulation

                    receivedBits = double(rxSymbols<0);

                    [decodedData,~,~,~] = ...
                        decodeHammingBlock(receivedBits,H);

                else

                    % Soft-decision LDPC decoding

                    channelLLR = 2*alpha*rxSymbols;

                    [decodedWord,~,~] = ...
                        ldpcBPDecode(channelLLR,H, ...
                        decoder,maxIterations);

                    % The generator matrix is systematic.
                    decodedData = decodedWord(1:k);

                end

                %% ERROR CALCULATION

                currentBitErrors = sum(decodedData~=data);

                currentBlockError = currentBitErrors>0;

                bitErrors = bitErrors+currentBitErrors;

                blockErrors = blockErrors+currentBlockError;

                frameHasError = frameHasError || currentBlockError;

            end

            %% FRAME ERROR

            if frameHasError
                frameErrors = frameErrors+1;
            end

        end

        %% CALCULATE PERFORMANCE METRICS

        totalInformationBits = numFrames*blocksPerFrame*k;

        totalBlocks = numFrames*blocksPerFrame;

        stats.BER(snrIndex) = ...
            bitErrors/totalInformationBits;

        stats.BLER(snrIndex) = ...
            blockErrors/totalBlocks;

        stats.FER(snrIndex) = ...
            frameErrors/numFrames;

        %% DISPLAY RESULTS

        fprintf('\n%s | Eb/N0 = %+5.1f dB\n', ...
            codeName,EbN0dB(snrIndex));

        fprintf('BER  = %.6e\n',stats.BER(snrIndex));

        fprintf('BLER = %.6e\n',stats.BLER(snrIndex));

        fprintf('FER  = %.6e\n',stats.FER(snrIndex));

    end

end
