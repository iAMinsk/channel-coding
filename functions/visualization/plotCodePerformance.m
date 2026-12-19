function plotCodePerformance(stats)
% plotCodePerformance
% Plots BER, BLER and FER against Eb/N0.
%
% Nonzero error rates are plotted as measured.
% Zero-error observations are displayed at their approximate
% 95% upper confidence bounds rather than being omitted.
%
% Required fields:
%   stats.name
%   stats.n
%   stats.k
%   stats.rate
%   stats.EbN0dB
%   stats.BER
%   stats.BLER
%   stats.FER
%
% Simulation counts are taken from the expanded statistics
% structure when available, or inferred from the older fields.

    %% 1. VALIDATE INPUT

    requiredFields = {'name', 'n', 'k', 'rate', ...
        'EbN0dB', 'BER', 'BLER', 'FER'};

    for i = 1:numel(requiredFields)
        if ~isfield(stats, requiredFields{i})
            error('Missing statistics field: %s', requiredFields{i});
        end
    end

    snr = stats.EbN0dB(:).';

    metricNames = {'BER', 'BLER', 'FER'};

    metricTitles = { ...
        'Bit Error Rate', ...
        'Block Error Rate', ...
        'Frame Error Rate'};

    %% 2. DETERMINE ACTUAL SIMULATION COUNTS

    numSNR = numel(snr);

    % Information bits simulated at each SNR.
    if isfield(stats, 'totalInformationBits')
        numInformationBits = stats.totalInformationBits(:).';
    else
        numInformationBits = repmat( ...
            stats.numFrames * stats.blocksPerFrame * stats.k, ...
            1, numSNR);
    end

    % Codewords simulated at each SNR.
    if isfield(stats, 'totalBlocks')
        numBlocks = stats.totalBlocks(:).';
    else
        numBlocks = repmat( ...
            stats.numFrames * stats.blocksPerFrame, ...
            1, numSNR);
    end

    % Frames simulated at each SNR.
    if isfield(stats, 'numFramesSimulated')
        numFrames = stats.numFramesSimulated(:).';
    else
        numFrames = repmat(stats.numFrames, 1, numSNR);
    end

    %% 3. DETERMINE ZERO-ERROR CONFIDENCE BOUNDS

    % Rule-of-three approximation:
    % upper 95% bound ~= -ln(0.05)/number of trials.

    confidenceFactor = -log(0.05);

    upperBER = min(1, confidenceFactor ./ numInformationBits);
    upperBLER = min(1, confidenceFactor ./ numBlocks);
    upperFER = min(1, confidenceFactor ./ numFrames);

    upperBounds = {upperBER, upperBLER, upperFER};

    %% 4. CREATE FIGURE

    figure('Name', [stats.name ' Performance'], ...
        'Color', 'w', ...
        'Position', [100 100 1350 450]);

    tiledlayout(1, 3, 'TileSpacing', 'compact', ...
        'Padding', 'compact');

    %% 5. PLOT EACH PERFORMANCE METRIC

    for i = 1:3

        nexttile;

        values = stats.(metricNames{i});
        values = values(:).';

        if numel(values) ~= numSNR
            error('%s must have one value for each SNR point.', ...
                metricNames{i});
        end

        if any(~isfinite(values)) || any(values < 0 | values > 1)
            error('%s contains invalid error-rate values.', ...
                metricNames{i});
        end

        zeroMask = values == 0;
        measuredMask = values > 0;

        hold on;

        %% Measured nonzero error rates

        if any(measuredMask)

            semilogy(snr(measuredMask), values(measuredMask), ...
                '-o', ...
                'LineWidth', 1.6, ...
                'MarkerSize', 6, ...
                'DisplayName', 'Measured error rate');

        end

        %% Zero-error observations

        if any(zeroMask)

            zeroUpperBound = upperBounds{i};

            semilogy(snr(zeroMask), zeroUpperBound(zeroMask), ...
                'v', ...
                'LineStyle', 'none', ...
                'MarkerSize', 8, ...
                'LineWidth', 1.5, ...
                'DisplayName', ...
                'Zero observed: 95% upper bound');

        end

        %% Axis formatting

        xlabel('E_b/N_0 (dB)');
        ylabel(metricNames{i});

        title(metricTitles{i});

        grid on;
        grid minor;

        % Preserve the complete requested SNR range.
        if numSNR == 1
            xlim(snr + [-1 1]);
        else
            xlim([min(snr), max(snr)]);
        end

        xticks(snr);

        % Set useful logarithmic limits.
        displayedValues = [ ...
            values(measuredMask), ...
            upperBounds{i}(zeroMask)];

        displayedValues = displayedValues( ...
            isfinite(displayedValues) & displayedValues > 0);

        if ~isempty(displayedValues)

            yMin = min(displayedValues);
            yMax = max(displayedValues);

            lowerLimit = max(yMin / 3, 1e-12);
            upperLimit = min(1, yMax * 3);

            if upperLimit <= lowerLimit
                upperLimit = lowerLimit * 10;
            end

            ylim([lowerLimit, upperLimit]);

        else

            ylim([1e-6, 1]);

        end

        if any(measuredMask) || any(zeroMask)
            legend('Location', 'best');
        else
            text(0.5, 0.5, 'No simulation data', ...
                'Units', 'normalized', ...
                'HorizontalAlignment', 'center');
        end

        hold off;

    end

    %% 6. OVERALL FIGURE TITLE

    sgtitle(sprintf('%s | n = %d, k = %d, R = %.4f', ...
        stats.name, stats.n, stats.k, stats.rate));

end
