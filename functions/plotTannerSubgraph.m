
function [variableNodes, checkNodes] = plotTannerSubgraph( ...
    H, seedVariable, maxVariableNodes, maxCheckNodes)
% Plot a small, connected portion of an LDPC Tanner graph.
%
% Variable nodes are shown as squares.
% Check nodes are shown as circles.
% An edge exists when H(checkNode, variableNode) = 1.

    % Default visualization parameters
    if nargin < 2 || isempty(seedVariable)
        seedVariable = 1;
    end

    if nargin < 3 || isempty(maxVariableNodes)
        maxVariableNodes = 6;
    end

    if nargin < 4 || isempty(maxCheckNodes)
        maxCheckNodes = 3;
    end

    % Validate the parity-check matrix
    if ~(isnumeric(H) || islogical(H)) || ...
            ~isreal(H) || isempty(H) || ...
            any(~isfinite(double(H(:)))) || ...
            any((H(:) ~= 0) & (H(:) ~= 1))

        error('H must be a nonempty binary matrix.');
    end

    H = logical(H);

    [numChecks, numVariables] = size(H);

    if ~isscalar(seedVariable) || ...
            seedVariable < 1 || ...
            seedVariable > numVariables || ...
            seedVariable ~= fix(seedVariable)

        error('Invalid seed variable index.');
    end

    if ~isscalar(maxVariableNodes) || ...
            maxVariableNodes < 1 || ...
            maxVariableNodes ~= fix(maxVariableNodes)

        error('maxVariableNodes must be a positive integer.');
    end

    if ~isscalar(maxCheckNodes) || ...
            maxCheckNodes < 1 || ...
            maxCheckNodes ~= fix(maxCheckNodes)

        error('maxCheckNodes must be a positive integer.');
    end

    maxVariableNodes = min(maxVariableNodes, numVariables);
    maxCheckNodes = min(maxCheckNodes, numChecks);

    % Start from one variable node
    variableNodes = seedVariable;
    checkNodes = [];

    % Expand the graph while respecting the node limits.
    % This produces a connected subgraph around the seed node.

    while true

        oldVariableCount = numel(variableNodes);
        oldCheckCount = numel(checkNodes);

        %% Variable nodes -> Check nodes

        for v = variableNodes

            neighboringChecks = find(H(:,v)).';

            for c = neighboringChecks

                if numel(checkNodes) >= maxCheckNodes
                    break;
                end

                if ~ismember(c,checkNodes)
                    checkNodes(end+1) = c;
                end

            end

            if numel(checkNodes) >= maxCheckNodes
                break;
            end

        end

        %% Check nodes -> Variable nodes

        for c = checkNodes

            neighboringVariables = find(H(c,:));

            for v = neighboringVariables

                if numel(variableNodes) >= maxVariableNodes
                    break;
                end

                if ~ismember(v,variableNodes)
                    variableNodes(end+1) = v;
                end

            end

            if numel(variableNodes) >= maxVariableNodes
                break;
            end

        end

        % Stop when no new nodes have been selected.

        if numel(variableNodes) == oldVariableCount && ...
                numel(checkNodes) == oldCheckCount
            break;
        end

    end

    if isempty(checkNodes)
        error('The selected variable node has no connected check nodes.');
    end

    %% GRAPH DRAWING

    numSelectedVariables = numel(variableNodes);
    numSelectedChecks = numel(checkNodes);

    % Vertical positions of the nodes
    variableY = numSelectedVariables:-1:1;
    checkY = numSelectedChecks:-1:1;

    figure('Name','LDPC Tanner Graph Subgraph', ...
        'Color','w');

    hold on;

    %% Draw edges first

    for c = 1:numSelectedChecks

        checkIndex = checkNodes(c);

        for v = 1:numSelectedVariables

            variableIndex = variableNodes(v);

            if H(checkIndex,variableIndex)

                plot([0 1],[variableY(v) checkY(c)], ...
                    'k-', ...
                    'LineWidth',1.3);

            end

        end

    end

    %% Draw variable nodes

    for v = 1:numSelectedVariables

        plot(0,variableY(v),'ks', ...
            'MarkerSize',11, ...
            'MarkerFaceColor','w', ...
            'LineWidth',1.5);

        text(-0.08,variableY(v), ...
            sprintf('V_{%d}',variableNodes(v)), ...
            'Interpreter','tex', ...
            'HorizontalAlignment','right', ...
            'VerticalAlignment','middle', ...
            'FontSize',11, ...
            'FontWeight','bold');

    end

    %% Draw check nodes

    for c = 1:numSelectedChecks

        plot(1,checkY(c),'ko', ...
            'MarkerSize',11, ...
            'MarkerFaceColor','w', ...
            'LineWidth',1.5);

        text(1.08,checkY(c), ...
            sprintf('C_{%d}',checkNodes(c)), ...
            'Interpreter','tex', ...
            'HorizontalAlignment','left', ...
            'VerticalAlignment','middle', ...
            'FontSize',11, ...
            'FontWeight','bold');

    end

    %% Formatting

    hVariable = plot(nan,nan,'ks', ...
        'MarkerSize',9,'MarkerFaceColor','w');

    hCheck = plot(nan,nan,'ko', ...
        'MarkerSize',9,'MarkerFaceColor','w');

    legend([hVariable hCheck], ...
        {'Variable nodes','Check nodes'}, ...
        'Location','best');

    title('A Small Subgraph of the LDPC Tanner Graph');

    xlim([-0.35 1.35]);
    ylim([0.3 max(numSelectedVariables,numSelectedChecks)+0.7]);

    axis off;

    hold off;

end
