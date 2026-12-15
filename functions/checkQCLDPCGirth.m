function hasCycle = checkQCLDPCGirth(shifts, Z, cycleLength)
% checkQCLDPCGirth
% Checks whether a Tanner graph cycle of the specified length
% exists in a QC-LDPC matrix, using protograph shift sums.
%
% INPUTS:
%   shifts      : Protograph shift matrix (-1 = absent block)
%   Z           : Lifting factor
%   cycleLength : Even cycle length to check (4, 6, 8, ...)
%
% OUTPUT:
%   hasCycle    : True if a closed non-backtracking walk with
%                 zero shift sum exists.
%
% A shift value of zero is a VALID circulant block.
% The function does not construct the lifted parity-check matrix.

    validateInputs(shifts, Z);

    if ~isscalar(cycleLength) || ...
       cycleLength < 4 || ...
       cycleLength ~= floor(cycleLength) || ...
       mod(cycleLength, 2) ~= 0

        error('cycleLength must be an even integer >= 4.');
    end

    [Mb, Nb] = size(shifts);
    numNodes = Mb + Nb;

    % Build the protograph adjacency representation.
    % Check nodes:   1 ... Mb
    % Variable nodes: Mb+1 ... Mb+Nb

    neighbors = cell(numNodes, 1);
    edgeShifts = cell(numNodes, 1);

    for r = 1:Mb
        for c = 1:Nb

            s = shifts(r,c);

            if s == -1
                continue;
            end

            checkNode = r;
            variableNode = Mb + c;

            % Check-to-variable traversal: +s
            neighbors{checkNode}(end+1) = variableNode;
            edgeShifts{checkNode}(end+1) = s;

            % Variable-to-check traversal: -s
            neighbors{variableNode}(end+1) = checkNode;
            edgeShifts{variableNode}(end+1) = -s;

        end
    end

    hasCycle = false;

    % Start the search from every protograph node.
    for startNode = 1:numNodes

        if searchWalk(startNode, 0, 0, 0)
            hasCycle = true;
            return;
        end

    end

    %--------------------------------------------------------------
    % Recursive non-backtracking walk search
    %--------------------------------------------------------------
    function found = searchWalk(currentNode, previousNode, ...
                                 depth, shiftSum)

        found = false;

        nodeNeighbors = neighbors{currentNode};
        nodeShifts = edgeShifts{currentNode};

        for edge = 1:length(nodeNeighbors)

            nextNode = nodeNeighbors(edge);

            % Do not immediately traverse the same edge backwards.
            if nextNode == previousNode
                continue;
            end

            nextDepth = depth + 1;
            nextSum = shiftSum + nodeShifts(edge);

            if nextDepth == cycleLength

                % The walk must return to its starting node.
                if nextNode == startNode && mod(nextSum, Z) == 0
                    found = true;
                    return;
                end

            elseif nextDepth < cycleLength

                if searchWalk(nextNode, currentNode, ...
                              nextDepth, nextSum)

                    found = true;
                    return;

                end
            end
        end
    end
end

%==================================================================
% Input validation
%==================================================================
function validateInputs(shifts, Z)

    if ~isnumeric(shifts) || ~ismatrix(shifts) || ...
       isempty(shifts) || ~isreal(shifts) || ...
       any(~isfinite(shifts(:)))

        error('shifts must be a nonempty finite real numeric matrix.');
    end

    if ~isscalar(Z) || ~isreal(Z) || ~isfinite(Z) || ...
       Z < 1 || Z ~= floor(Z)

        error('Z must be a positive integer.');
    end

    if any(shifts(:) ~= floor(shifts(:))) || ...
       any(shifts(:) < -1 | shifts(:) >= Z)

        error('Shift values must be -1 or integers from 0 to Z-1.');
    end
end
function [outputArg1,outputArg2] = chec(inputArg1,inputArg2)
%CHEC Summary of this function goes here
%   Detailed explanation goes here
outputArg1 = inputArg1;
outputArg2 = inputArg2;
end

