function [H, shifts] = makeQCLDPC(K, N, rowWeight, colWeight, minGirth)
% makeQCLDPC
% Generates a regular QC-LDPC parity-check matrix.
%
% INPUTS:
%   K          : Number of information bits
%   N          : Codeword length
%   rowWeight  : Check-node degree
%   colWeight  : Variable-node degree
%   minGirth   : Required minimum Tanner graph girth (even integer >= 4)
%
% OUTPUTS:
%   H          : Sparse binary parity-check matrix
%   shifts     : QC protograph shift matrix
%                -1 = absent block
%                 0 to Z-1 = circulant shift
%
% The function:
%   1. Finds a feasible lifting factor.
%   2. Constructs a regular protograph.
%   3. Assigns circulant shifts.
%   4. Checks the requested minimum girth.
%   5. Checks that H has full row rank over GF(2).
%
% For minGirth = 4, no cycle search is necessary.
%
% NOTE:
%   This implementation uses bounded randomized shift assignment,
%   not exhaustive enumeration of all possible QC matrices.

    %% 1. Configuration

    MAX_CODEWORD_LENGTH = 1000;
    MAX_SHIFT_TRIALS = 10000;

    %% 2. Validate inputs

    inputs = [K, N, rowWeight, colWeight, minGirth];

    if any(~isfinite(inputs)) || any(inputs ~= floor(inputs))
        error('All input parameters must be finite integers.');
    end

    if K <= 0 || N <= K
        error('Require 0 < K < N.');
    end

    if N > MAX_CODEWORD_LENGTH
        error('Codeword length exceeds the configured maximum of %d.', ...
              MAX_CODEWORD_LENGTH);
    end

    if rowWeight < 2 || colWeight < 2
        error('LDPC rowWeight and colWeight must be at least 2.');
    end

    if minGirth < 4 || mod(minGirth, 2) ~= 0
        error('minGirth must be an even integer >= 4.');
    end

    M = N - K;

    % Regular LDPC degree consistency.
    if N * colWeight ~= M * rowWeight
        error(['Inconsistent degree parameters: ', ...
               'N*colWeight must equal (N-K)*rowWeight.']);
    end

    %% 3. Find a feasible lifting factor

    commonDivisor = gcd(M, N);

    possibleZ = divisors(commonDivisor);
    possibleZ = sort(possibleZ, 'descend');

    Z = [];

    for z = possibleZ

        MbCandidate = M / z;
        NbCandidate = N / z;

        % Every protograph row and column must have enough
        % available positions for its required degree.
        if rowWeight <= NbCandidate && ...
           colWeight <= MbCandidate

            Z = z;
            break;

        end
    end

    if isempty(Z)
        error('No feasible lifting factor was found.');
    end

    Mb = M / Z;
    Nb = N / Z;

    fprintf('\n========== QC-LDPC GENERATION ==========\n');
    fprintf('K: %d\n', K);
    fprintf('N: %d\n', N);
    fprintf('M: %d\n', M);
    fprintf('Lifting factor Z: %d\n', Z);
    fprintf('Protograph dimensions: %d x %d\n', Mb, Nb);
    fprintf('Required row weight: %d\n', rowWeight);
    fprintf('Required column weight: %d\n', colWeight);
    fprintf('Required minimum girth: %d\n', minGirth);

    %% 4. Construct a regular protograph

    % Initialize all blocks as absent.
    base = -ones(Mb, Nb);

    % Construct a deterministic regular bipartite protograph.
    % Each variable-node column receives colWeight edges.
    %
    % The degree consistency condition guarantees that every
    % check-node row receives exactly rowWeight edges.

    for c = 0:Nb-1

        for d = 0:colWeight-1

            r = mod(c * colWeight + d, Mb);

            base(r+1, c+1) = 0;

        end
    end

    %% 5. Validate protograph degrees

    actualRowWeights = sum(base >= 0, 2);
    actualColWeights = sum(base >= 0, 1);

    if any(actualRowWeights ~= rowWeight) || ...
       any(actualColWeights ~= colWeight)

        error('Generated protograph does not satisfy regular degrees.');
    end

    if ~any(base(:) >= 0)
        error('Generated protograph contains no edges.');
    end

    % Find all existing protograph edges.
    [edgeRows, edgeCols] = find(base >= 0);

    numEdges = length(edgeRows);

    fprintf('Protograph edges: %d\n', numEdges);
    fprintf('Absent blocks: %d\n', nnz(base == -1));

    %% 6. Assign shifts and search for a valid candidate

    found = false;
    shifts = base;

    for trial = 1:MAX_SHIFT_TRIALS

        % Assign a random circulant shift to every existing edge.
        shiftsCandidate = base;

        randomShifts = randi([0, Z-1], numEdges, 1);

        for e = 1:numEdges
            shiftsCandidate(edgeRows(e), edgeCols(e)) = ...
                randomShifts(e);
        end

        % Verify the protograph has not become invalid.
        candidateRowWeights = sum(shiftsCandidate >= 0, 2);
        candidateColWeights = sum(shiftsCandidate >= 0, 1);

        if any(candidateRowWeights ~= rowWeight) || ...
           any(candidateColWeights ~= colWeight)

            continue;
        end

        % Check the requested minimum girth.
        % For girth 4 this returns immediately without cycle search.
        if ~checkQCLDPCMinimumGirth( ...
                shiftsCandidate, Z, minGirth)

            continue;
        end

        %% 7. Construct candidate parity-check matrix

        Hcandidate = buildLiftedMatrix(shiftsCandidate, Z);

        %% 8. Verify full row rank over GF(2)

        if rankGF2(Hcandidate) ~= M
            continue;
        end

        % Candidate accepted.
        H = Hcandidate;
        shifts = shiftsCandidate;

        found = true;

        fprintf('Valid candidate found after %d trial(s).\n', trial);
        break;

    end

    if ~found
        error(['No valid matrix found after %d trials. ', ...
               'This does not prove that no valid QC-LDPC matrix exists. ', ...
               'Try another protograph or increase MAX_SHIFT_TRIALS.'], ...
               MAX_SHIFT_TRIALS);
    end

    %% 9. Final validation

    if size(H,1) ~= M || size(H,2) ~= N
        error('Generated matrix has incorrect dimensions.');
    end

    if any(full(sum(H,1)) ~= colWeight)
        error('Final variable-node degree validation failed.');
    end

    if any(full(sum(H,2)) ~= rowWeight)
        error('Final check-node degree validation failed.');
    end

    fprintf('\n========== GENERATION SUCCESSFUL ==========\n');
    fprintf('H dimensions: %d x %d\n', size(H,1), size(H,2));
    fprintf('Variable-node degree: %d\n', colWeight);
    fprintf('Check-node degree: %d\n', rowWeight);
    fprintf('GF(2) rank: %d\n', M);
    fprintf('Minimum girth requirement: %d\n', minGirth);
    fprintf('===========================================\n');

end

%==================================================================
% Construct the lifted sparse parity-check matrix.
%==================================================================
function H = buildLiftedMatrix(shifts, Z)

    [Mb, Nb] = size(shifts);

    [edgeRows, edgeCols] = find(shifts >= 0);

    numEdges = length(edgeRows);
    totalOnes = numEdges * Z;

    rowIndices = zeros(totalOnes, 1);
    colIndices = zeros(totalOnes, 1);

    position = 1;

    for e = 1:numEdges

        r = edgeRows(e);
        c = edgeCols(e);
        s = shifts(r,c);

        z = (0:Z-1)';

        rows = (r-1)*Z + z + 1;
        cols = (c-1)*Z + mod(z+s, Z) + 1;

        indices = position:(position+Z-1);

        rowIndices(indices) = rows;
        colIndices(indices) = cols;

        position = position + Z;

    end

    H = sparse(rowIndices, colIndices, 1, ...
               Mb*Z, Nb*Z);

end

%==================================================================
% Calculate matrix rank over GF(2).
%==================================================================
function r = rankGF2(H)

    A = logical(full(H));

    [m, n] = size(A);

    r = 0;

    for col = 1:n

        pivot = find(A(r+1:m, col), 1);

        if isempty(pivot)
            continue;
        end

        pivot = pivot + r;

        % Swap pivot row into position.
        if pivot ~= r+1

            temp = A(r+1,:);
            A(r+1,:) = A(pivot,:);
            A(pivot,:) = temp;

        end

        % Eliminate all other ones in the pivot column.
        rowsToEliminate = find(A(:,col));
        rowsToEliminate(rowsToEliminate == r+1) = [];

        for row = rowsToEliminate'

            A(row,:) = xor(A(row,:), A(r+1,:));

        end

        r = r + 1;

        if r == m
            break;
        end

    end

end

%==================================================================
% Find positive integer divisors.
%==================================================================
function d = divisors(n)

    d = find(mod(n, 1:n) == 0);

end
