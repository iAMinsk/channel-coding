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
