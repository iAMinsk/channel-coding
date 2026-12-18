function stats = simulateCodePerformance( ...
    codeName, decoderType, EbN0dB, numFrames, blocksPerFrame, ...
    H, G, decoder, maxIterations, targetBitErrors)

% simulateCodePerformance
% Monte Carlo performance simulation for binary block codes.
%
% Supported decoder types:
%   'hamming' : Hard-decision Hamming decoder.
%   'ldpc'    : Soft-decision LDPC belief-propagation decoder.
%
% INPUTS:
%   codeName       : Name used in result labels.
%   decoderType    : 'hamming' or 'ldpc'.
%   EbN0dB         : Vector of Eb/N0 values in dB.
%   numFrames      : Maximum number of frames per SNR.
%   blocksPerFrame : Number of codewords in each frame.
%   H              : Parity-check matrix.
%   G              : Systematic generator matrix.
%   decoder        : LDPC decoder structure; empty for Hamming.
%   maxIterations  : Maximum LDPC decoding iterations.
%   targetBitErrors: Stop after this many information-bit errors.
%                    Default = 200.
%
% OUTPUT:
%   stats: Structure containing BER, BLER, FER, raw error counts,
%          simulation budgets, and zero-error confidence bounds.
%
% CHANNEL:
%   BPSK + unit-variance AWGN.
%   Eb/N0 normalization uses the actual code rate.
%
% The simulation stops at each SNR when either:
%   1. targetBitErrors have been observed, or
%   2. numFrames have been completed.
%
% Frames are completed before stopping, so FER remains well-defined.

    %% 1. INPUT DEFAULTS AND VALIDATION

    if nargin < 10 || isempty(targetBitErrors)
        targetBitErrors = 200;
    end

    decoderType = lower(char(decoderType));

    EbN0dB = EbN0dB(:).';

    [~, n] = size(H);
    [k, nG] = size(G);

    if nG ~= n
        error('H and G have incompatible dimensions.');
    end

    if any(any(mod(H * G.', 2)))
        error('H*G'' must equal zero over GF(2).');
    end

    if ~any(strcmp(decoderType, {'hamming', 'ldpc'}))
        error('decoderType must be hamming or ldpc.');
    end

    if strcmp(decoderType, 'ldpc') && isempty(decoder)
        error('An LDPC decoder structure is required.');
    end

    if ~isscalar(numFrames) || ...
            numFrames < 1 || numFrames ~= fix(numFrames)
        error('numFrames must be a positive integer.');
    end

    if ~isscalar(blocksPerFrame) || ...
            blocksPerFrame < 1 || blocksPerFrame ~= fix(blocksPerFrame)
        error('blocksPerFrame must be a positive integer.');
    end

    if ~isscalar(maxIterations) || ...
            maxIterations < 1 || maxIterations ~= fix(maxIterations)
        error('maxIterations must be a positive integer.');
    end

    if ~isscalar(targetBitErrors) || ...
            targetBitErrors < 1 || ...
            targetBitErrors ~= fix(targetBitErrors)
        error('targetBitErrors must be a positive integer.');
    end

    if isempty(EbN0dB) || any(~isfinite(EbN0dB))
        error('EbN0dB must contain finite values.');
    end

    R = k / n;

    numSNR = numel(EbN0dB);

    %% 2. INITIALIZE RESULT STRUCTURE

    stats.name = codeName;
    stats.codeType = decoderType;

    stats.n = n;
    stats.k = k;
    stats.rate = R;

    stats.EbN0dB = EbN0dB;

    stats.BER = zeros(1, numSNR);
    stats.BLER = zeros(1, numSNR);
    stats.FER = zeros(1, numSNR);

    stats.bitErrors = zeros(1, numSNR);
    stats.blockErrors = zeros(1, numSNR);
    stats.frameErrors = zeros(1, numSNR);

    stats.totalInformationBits = zeros(1, numSNR);
    stats.totalBlocks = zeros(1, numSNR);
    stats.numFramesSimulated = zeros(1, numSNR);

    % Approximate 95% upper bound when zero errors are observed.
    stats.BER95Upper = NaN(1, numSNR);

    stats.maxFrames = numFrames;
    stats.blocksPerFrame = blocksPerFrame;
    stats.targetBitErrors = targetBitErrors;
    stats.maxIterations = maxIterations;

    %% 3. MONTE CARLO SIMULATION

    for snrIndex = 1:numSNR

        gammaB = 10^(EbN0dB(snrIndex) / 10);

        % BPSK amplitude for unit-variance AWGN.
        alpha = sqrt(2 * R * gammaB);

        bitErrors = 0;
        blockErrors = 0;
        frameErrors = 0;

        framesSimulated = 0;
        blocksSimulated = 0;

        %% FRAME LOOP

        while framesSimulated < numFrames && ...
                bitErrors < targetBitErrors

            frameHasError = false;

            %% CODEWORD LOOP

            for block = 1:blocksPerFrame

                % Generate random information bits.
                data = randi([0 1], 1, k);

                % Encode.
                codeword = mod(data * G, 2);

                % BPSK modulation.
                txSymbols = 1 - 2 * codeword;

                % AWGN channel.
                rxSymbols = alpha * txSymbols + randn(1, n);

                %% DECODING

                if strcmp(decoderType, 'hamming')

                    receivedBits = double(rxSymbols < 0);

                    [decodedData, ~, ~, ~] = ...
                        decodeHammingBlock(receivedBits, H);

                else

                    channelLLR = 2 * alpha * rxSymbols;

                    [decodedWord, ~, ~] = ...
                        ldpcBPDecode(channelLLR, H, ...
                        decoder, maxIterations);

                    % G must be in systematic form.
                    decodedData = decodedWord(1:k);

                end

                %% ERROR COUNTING

                currentBitErrors = nnz(decodedData ~= data);

                currentBlockError = currentBitErrors > 0;

                bitErrors = bitErrors + currentBitErrors;
                blockErrors = blockErrors + currentBlockError;

                frameHasError = frameHasError || currentBlockError;

                blocksSimulated = blocksSimulated + 1;

            end

            %% FRAME ERROR COUNTING

            if frameHasError
                frameErrors = frameErrors + 1;
            end

            framesSimulated = framesSimulated + 1;

        end

        %% 4. CALCULATE PERFORMANCE METRICS

        totalInformationBits = blocksSimulated * k;

        stats.bitErrors(snrIndex) = bitErrors;
        stats.blockErrors(snrIndex) = blockErrors;
        stats.frameErrors(snrIndex) = frameErrors;

        stats.totalInformationBits(snrIndex) = totalInformationBits;
        stats.totalBlocks(snrIndex) = blocksSimulated;
        stats.numFramesSimulated(snrIndex) = framesSimulated;

        stats.BER(snrIndex) = bitErrors / totalInformationBits;
        stats.BLER(snrIndex) = blockErrors / blocksSimulated;
        stats.FER(snrIndex) = frameErrors / framesSimulated;

        % Rule-of-three approximation:
        % with zero observed errors, the 95% upper bound is about 3/N.
        if bitErrors == 0
            stats.BER95Upper(snrIndex) = ...
                -log(0.05) / totalInformationBits;
        end

        %% 5. DISPLAY RESULTS

        fprintf('\n%s | Eb/N0 = %+5.1f dB\n', ...
            codeName, EbN0dB(snrIndex));

        fprintf('Frames simulated: %d / %d\n', ...
            framesSimulated, numFrames);

        fprintf('Codewords simulated: %d\n', blocksSimulated);
        fprintf('Information bits simulated: %d\n', ...
            totalInformationBits);

        fprintf('Bit errors: %d\n', bitErrors);
        fprintf('Block errors: %d\n', blockErrors);
        fprintf('Frame errors: %d\n', frameErrors);

        fprintf('BER  = %.6e\n', stats.BER(snrIndex));
        fprintf('BLER = %.6e\n', stats.BLER(snrIndex));
        fprintf('FER  = %.6e\n', stats.FER(snrIndex));

        if bitErrors == 0
            fprintf('Approx. 95%% BER upper bound: %.6e\n', ...
                stats.BER95Upper(snrIndex));
        end

    end

end
