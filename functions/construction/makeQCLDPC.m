function [H, shifts] = makeQCLDPC(K, N, rowWeight, colWeight, minGirth)
% makeQCLDPC
% Generates a regular QC-LDPC parity-check matrix.
%
% INPUTS:
%   K          : Number of information bits
%   N          : Codeword length
%   rowWeight  : Check-node degree
%   colWeight  : Variable-node degree
%   minGirth   : Required minimum Tanner graph girth
%
% OUTPUTS:
%   H          : Sparse binary parity-check matrix
%   shifts     : Protograph shift matrix (-1 = absent block)
%
% Uses randomized shift assignment and bounded search.

    %% 1. Configuration

    MAX_CODEWORD_LENGTH = 1000;
    MAX_SHIFT_TRIALS = 50000;

    %% 2. Input validation

    inputs = [K, N, rowWeight, colWeight, minGirth];

    if any(~isfinite(inputs)) || any(inputs ~= floor(inputs))
        error('All parameters must be finite integers.');
    end

    if K <= 0 || N <= K
        error('Require 0 < K < N.');
    end

    if N > MAX_CODEWORD_LENGTH
        error('Codeword length exceeds the configured limit.');
    end

    if rowWeight < 2 || colWeight < 2
        error('Row and column weights must be at least 2.');
    end

    if minGirth < 4 || mod(minGirth,2) ~= 0
        error('minGirth must be an even integer >= 4.');
    end

    M = N-K;

    if N*colWeight ~= M*rowWeight
        error('Inconsistent regular LDPC degree parameters.');
    end

    %% 3. Find feasible lifting factors

    commonDivisor = gcd(M,N);

    possibleZ = divisors(commonDivisor);
    possibleZ = sort(possibleZ,'descend');

    feasibleZ = [];

    for z = possibleZ

        MbCandidate = M/z;
        NbCandidate = N/z;

        if rowWeight <= NbCandidate && ...
           colWeight <= MbCandidate

            feasibleZ(end+1) = z;

        end
    end

    if isempty(feasibleZ)
        error('No feasible lifting factor exists.');
    end

    fprintf('\n========== QC-LDPC GENERATION ==========\n');

    fprintf('K: %d\n',K);
    fprintf('N: %d\n',N);
    fprintf('Required row weight: %d\n',rowWeight);
    fprintf('Required column weight: %d\n',colWeight);
    fprintf('Required minimum girth: %d\n',minGirth);

    %% 4. Try feasible lifting factors

    found = false;

    for zIndex = 1:length(feasibleZ)

        Z = feasibleZ(zIndex);

        Mb = M/Z;
        Nb = N/Z;

        fprintf('\nTrying Z = %d, protograph = %d x %d\n', ...
                Z,Mb,Nb);

        %% 5. Construct regular protograph

        base = -ones(Mb,Nb);

        for c = 0:Nb-1

            for d = 0:colWeight-1

                r = mod(c*colWeight+d,Mb);

                base(r+1,c+1) = 0;

            end
        end

        % Validate regular degrees.

        if any(sum(base >= 0,2) ~= rowWeight) || ...
           any(sum(base >= 0,1) ~= colWeight)

            fprintf('Invalid protograph degrees. Skipping Z.\n');
            continue;

        end

        % Reject identical protograph rows.
        % Identical row supports create a guaranteed GF(2)
        % dependency between the corresponding lifted row groups.

        duplicateRows = false;

        for r1 = 1:Mb-1
            for r2 = r1+1:Mb

                if isequal(base(r1,:) >= 0, base(r2,:) >= 0)
                    duplicateRows = true;
                    break;
                end

            end

            if duplicateRows
                break;
            end
        end

        if duplicateRows
            fprintf('Duplicate protograph rows. Skipping Z.\n');
            continue;
        end

        [edgeRows,edgeCols] = find(base >= 0);

        numEdges = length(edgeRows);

        fprintf('Protograph edges: %d\n',numEdges);

        %% 6. Randomized shift assignment

        for trial = 1:MAX_SHIFT_TRIALS

            shiftsCandidate = base;

            randomShifts = randi([0,Z-1],numEdges,1);

            for e = 1:numEdges

                shiftsCandidate(edgeRows(e),edgeCols(e)) = ...
                    randomShifts(e);

            end

            % Ensure no absent block has been modified.
            if nnz(shiftsCandidate == -1) ~= nnz(base == -1)
                continue;
            end

            %% 7. Minimum girth validation

            if minGirth >= 6

                % Fast direct 4-cycle test.
                if has4Cycle(shiftsCandidate,Z)
                    continue;
                end

                % Check additional forbidden cycles for larger
                % requested minimum girths.
                if minGirth >= 8

                    if ~checkQCLDPCMinimumGirth( ...
                            shiftsCandidate,Z,minGirth)
                        continue;
                    end

                end
            end

            %% 8. Construct lifted matrix

            Hcandidate = buildLiftedMatrix(shiftsCandidate,Z);

            %% 9. Check full row rank

            if rankGF2(Hcandidate) ~= M
                continue;
            end

            % Candidate accepted.

            H = Hcandidate;
            shifts = shiftsCandidate;

            found = true;

            fprintf('Valid matrix found!\n');
            fprintf('Lifting factor: %d\n',Z);
            fprintf('Trials: %d\n',trial);

            break;

        end

        if found
            break;
        end

        fprintf('No valid matrix found for Z = %d.\n',Z);

    end

    %% 10. Final result

    if ~found
        error(['No valid matrix found for any feasible lifting factor. ', ...
               'Increase MAX_SHIFT_TRIALS or change the protograph ', ...
               'construction.']);
    end

    fprintf('\n========== GENERATION SUCCESSFUL ==========\n');

    fprintf('H dimensions: %d x %d\n',size(H,1),size(H,2));
    fprintf('Lifting factor: %d\n',Z);
    fprintf('Variable-node degree: %d\n',colWeight);
    fprintf('Check-node degree: %d\n',rowWeight);
    fprintf('GF(2) rank: %d\n',M);
    fprintf('===========================================\n');

end

%==================================================================
% Direct 4-cycle detection using circulant shift sums.
%==================================================================
function result = has4Cycle(shifts,Z)

    [Mb,Nb] = size(shifts);

    result = false;

    for r1 = 1:Mb-1

        for r2 = r1+1:Mb

            commonCols = find( ...
                shifts(r1,:) >= 0 & shifts(r2,:) >= 0);

            for a = 1:length(commonCols)-1

                for b = a+1:length(commonCols)

                    c1 = commonCols(a);
                    c2 = commonCols(b);

                    shiftSum = shifts(r1,c1) ...
                             - shifts(r1,c2) ...
                             - shifts(r2,c1) ...
                             + shifts(r2,c2);

                    if mod(shiftSum,Z) == 0

                        result = true;
                        return;

                    end
                end
            end
        end
    end
end

%==================================================================
% Construct sparse lifted parity-check matrix.
%==================================================================
function H = buildLiftedMatrix(shifts,Z)

    [Mb,Nb] = size(shifts);

    [edgeRows,edgeCols] = find(shifts >= 0);

    numEdges = length(edgeRows);

    totalOnes = numEdges*Z;

    rowIndices = zeros(totalOnes,1);
    colIndices = zeros(totalOnes,1);

    position = 1;

    for e = 1:numEdges

        r = edgeRows(e);
        c = edgeCols(e);
        s = shifts(r,c);

        z = (0:Z-1)';

        rows = (r-1)*Z+z+1;
        cols = (c-1)*Z+mod(z+s,Z)+1;

        indices = position:position+Z-1;

        rowIndices(indices) = rows;
        colIndices(indices) = cols;

        position = position+Z;

    end

    H = sparse(rowIndices,colIndices,1,Mb*Z,Nb*Z);

end

%==================================================================
% GF(2) matrix rank.
%==================================================================
function r = rankGF2(H)

    A = logical(full(H));

    [m,n] = size(A);

    r = 0;

    for col = 1:n

        pivot = find(A(r+1:m,col),1);

        if isempty(pivot)
            continue;
        end

        pivot = pivot+r;

        if pivot ~= r+1

            temp = A(r+1,:);
            A(r+1,:) = A(pivot,:);
            A(pivot,:) = temp;

        end

        rows = find(A(:,col));
        rows(rows == r+1) = [];

        for row = rows'

            A(row,:) = xor(A(row,:),A(r+1,:));

        end

        r = r+1;

        if r == m
            break;
        end

    end
end

%==================================================================
% Integer divisors.
%==================================================================
function d = divisors(n)

    d = find(mod(n,1:n) == 0);

end
