
function plotLLRHistory(llrHistory,bitIndices)

% Plot the posterior LLR evolution of selected variable nodes.
%
% Positive LLR -> bit 0 is more likely.
% Negative LLR -> bit 1 is more likely.
% Larger absolute LLR -> greater confidence.

    if isempty(llrHistory) || ~isnumeric(llrHistory) || ...
            ~isreal(llrHistory) || any(~isfinite(llrHistory(:)))

        error('llrHistory must contain finite real values.');
    end

    if isempty(bitIndices) || ...
            any(bitIndices < 1) || ...
            any(bitIndices > size(llrHistory,1)) || ...
            any(bitIndices ~= fix(bitIndices))

        error('Invalid variable-node indices.');
    end

    if numel(unique(bitIndices)) ~= numel(bitIndices)
        error('bitIndices must not contain duplicate values.');
    end

    numSnapshots = size(llrHistory,2);

    % Iteration zero is the initial channel LLR.
    iterationNumbers = 0:numSnapshots-1;

    figure('Name','LDPC LLR Evolution','Color','w');

    hold on;

    %% Plot selected variable nodes

    for p = 1:numel(bitIndices)

        bitIndex = bitIndices(p);

        plot(iterationNumbers,llrHistory(bitIndex,:), ...
            '-o', ...
            'LineWidth',1.5, ...
            'MarkerSize',5, ...
            'DisplayName',sprintf('V_{%d}',bitIndex));

    end

    %% Decision threshold: LLR = 0

    plot([0 max(1,numSnapshots-1)],[0 0], ...
        'k--', ...
        'LineWidth',1.2, ...
        'DisplayName','Decision threshold');

    %% Formatting

    xlabel('Decoding iteration');

    ylabel('A posteriori LLR');

    title('Evolution of Selected Bit LLRs');

    xticks(iterationNumbers);

    grid on;
    grid minor;

    legend('Location','best');

    hold off;

end
