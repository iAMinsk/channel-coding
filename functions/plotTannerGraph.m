function [variableNodes, checkNodes] = plotTannerGraph( ...
    H, mode, seedVariable, maxVariableNodes, maxCheckNodes)
% PLOTTANNERGRAPH Draw a Tanner graph with two fixed horizontal rows.
% Check nodes (C) are on the TOP row.
% Variable nodes (V) are on the BOTTOM row.
%
% Modes:
%   'full'  - display the complete Tanner graph
%   'local' - display a limited neighborhood around a variable node
%
% Outputs:
%   variableNodes - indices of displayed variable nodes
%   checkNodes    - indices of displayed check nodes

    if nargin < 2 || isempty(mode)
        mode = 'local';
    end
    if nargin < 3 || isempty(seedVariable)
        seedVariable = 1;
    end
    if nargin < 4 || isempty(maxVariableNodes)
        maxVariableNodes = 12;
    end
    if nargin < 5 || isempty(maxCheckNodes)
        maxCheckNodes = 8;
    end

    [numChecks, numVariables] = size(H);

    if ~ismatrix(H) || isempty(H)
        error('H must be a nonempty parity-check matrix.');
    end

    if seedVariable < 1 || seedVariable > numVariables || ...
            seedVariable ~= floor(seedVariable)
        error('seedVariable must be a valid variable-node index.');
    end

    H = spones(sparse(H));

    % Select nodes to display.
    switch lower(mode)
        case 'full'
            variableNodes = 1:numVariables;
            checkNodes = 1:numChecks;

        case 'local'
            variableNodes = seedVariable;
            checkNodes = [];

            % Expand the neighborhood alternately through V and C nodes.
            changed = true;

            while changed
                oldVariableCount = numel(variableNodes);
                oldCheckCount = numel(checkNodes);

                % Find checks connected to the selected variables.
                connectedChecks = find(any(H(:, variableNodes), 2)).';

                for c = connectedChecks
                    if ~ismember(c, checkNodes) && ...
                            numel(checkNodes) < maxCheckNodes
                        checkNodes(end + 1) = c;
                    end
                end

                % Find variables connected to the selected checks.
                if ~isempty(checkNodes)
                    connectedVariables = find(any(H(checkNodes, :), 1));

                    for v = connectedVariables
                        if ~ismember(v, variableNodes) && ...
                                numel(variableNodes) < maxVariableNodes
                            variableNodes(end + 1) = v;
                        end
                    end
                end

                changed = numel(variableNodes) > oldVariableCount || ...
                          numel(checkNodes) > oldCheckCount;

                if numel(variableNodes) >= maxVariableNodes && ...
                        numel(checkNodes) >= maxCheckNodes
                    break;
                end
            end

            variableNodes = sort(variableNodes);
            checkNodes = sort(checkNodes);

        otherwise
            error('Mode must be either ''full'' or ''local''.');
    end

    % Extract edges belonging to the selected subgraph.
    Hsub = H(checkNodes, variableNodes);
    [edgeChecks, edgeVariables] = find(Hsub);

    % Assign independent horizontal coordinates to each row.
    xVariables = linspace(0, 1, numel(variableNodes));
    xChecks = linspace(0, 1, numel(checkNodes));

    % Convert edge indices to plot coordinates.
    edgeX = zeros(3 * numel(edgeChecks), 1);
    edgeY = zeros(3 * numel(edgeChecks), 1);

    for e = 1:numel(edgeChecks)
        idx = 3 * e - 2;

        edgeX(idx:idx+2) = [ ...
            xChecks(edgeChecks(e)); ...
            xVariables(edgeVariables(e)); ...
            NaN];

        edgeY(idx:idx+2) = [1; 0; NaN];
    end

    figure('Color', 'w', 'Name', 'Tanner Graph');
    hold on;

    % Draw edges first so that nodes appear above them.
    plot(edgeX, edgeY, 'Color', [0.65 0.65 0.65], ...
        'LineWidth', 0.8);

    % Check nodes: top row.
    scatter(xChecks, ones(size(xChecks)), 75, ...
        'o', 'MarkerFaceColor', [0.90 0.35 0.25], ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1);

    % Variable nodes: bottom row.
    scatter(xVariables, zeros(size(xVariables)), 75, ...
        's', 'MarkerFaceColor', [0.25 0.55 0.90], ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1);

    % Add labels for local graphs. Full graphs can become too crowded.
    if strcmpi(mode, 'local')
        for i = 1:numel(checkNodes)
            text(xChecks(i), 1.08, sprintf('C%d', checkNodes(i)), ...
                'HorizontalAlignment', 'center', ...
                'FontSize', 9, 'FontWeight', 'bold');
        end

        for i = 1:numel(variableNodes)
            text(xVariables(i), -0.12, sprintf('V%d', variableNodes(i)), ...
                'HorizontalAlignment', 'center', ...
                'FontSize', 9, 'FontWeight', 'bold');
        end
    end

    % Formatting.
    xlim([-0.08 1.08]);
    ylim([-0.25 1.25]);
    set(gca, 'XTick', [], 'YTick', [], 'Box', 'off');
    axis off;

    title(sprintf('Tanner Graph (%s)', lower(mode)));
    hold off;
end