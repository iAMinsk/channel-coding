function [girth, shortestCycle] = calculateLDPCGirth(H)
% CALCULATELDPCGIRTH Calculate the Tanner graph girth of a binary matrix.
%
% Inputs:
%   H             - Binary parity-check matrix (sparse or full).
%
% Outputs:
%   girth         - Length of the shortest cycle.
%                   Inf if the Tanner graph is cycle-free.
%   shortestCycle - Empty for now; reserved for future cycle tracing.
%
% Method:
%   Breadth-first search (BFS) from every variable node.
%
% This function works with QC-LDPC, SC-LDPC and general LDPC matrices.

    %% 1. Validate input

    if ~isnumeric(H) && ~islogical(H)
        error('H must be a numeric or logical matrix.');
    end

    if isempty(H) || ~ismatrix(H) || any(~isfinite(nonzeros(H)))
        error('H must be a nonempty finite matrix.');
    end

    if any(H(:) ~= 0 & H(:) ~= 1)
        error('H must be a binary matrix.');
    end

    [numChecks, numVariables] = size(H);

    % Convert to sparse logical representation.
    H = sparse(logical(H));

    %% 2. Construct Tanner graph adjacency

    % Variable nodes: 1 to numVariables
    % Check nodes: numVariables+1 to numVariables+numChecks

    numNodes = numVariables + numChecks;

    [checkIndex, variableIndex] = find(H);

    numEdges = numel(checkIndex);

    adjacency = cell(numNodes,1);

    for e = 1:numEdges

        v = variableIndex(e);
        c = numVariables + checkIndex(e);

        adjacency{v}(end+1) = c;
        adjacency{c}(end+1) = v;

    end

    %% 3. Breadth-first search

    girth = Inf;
    shortestCycle = [];

    % Start BFS from every variable node.
    for root = 1:numVariables

        distance = -ones(numNodes,1);
        parent = zeros(numNodes,1);

        queue = zeros(numNodes,1);

        head = 1;
        tail = 1;

        queue(tail) = root;
        distance(root) = 0;

        while head <= tail

            u = queue(head);
            head = head + 1;

           

            neighbors = adjacency{u};

            for j = 1:numel(neighbors)

                v = neighbors(j);

                if distance(v) == -1

                    distance(v) = distance(u) + 1;
                    parent(v) = u;

                    tail = tail + 1;
                    queue(tail) = v;

                elseif parent(u) ~= v

                    % A non-tree edge closes a cycle.
                    candidate = distance(u) + distance(v) + 1;

                    if candidate < girth
                        girth = candidate;
                    end

                end

            end

        end

    end

    %% 4. Return result

    if isinf(girth)
        fprintf('Tanner graph is cycle-free.\n');
    else
        fprintf('Minimum Tanner graph girth: %d\n',girth);
    end

end
