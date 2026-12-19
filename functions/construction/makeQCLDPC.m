function [H, shifts, Z, info] = ...
    makeQCLDPC(K, N, rowWeight, colWeight, minGirth)
% makeQCLDPC
% Generates a regular quasi-cyclic LDPC parity-check matrix.
%
% INPUTS:
%   K          : Number of information bits.
%   N          : Codeword length.
%   rowWeight  : Check-node degree.
%   colWeight  : Variable-node degree.
%   minGirth   : Required minimum Tanner graph girth.
%
% OUTPUTS:
%   H      : Sparse binary parity-check matrix.
%   shifts : QC protograph shift matrix.
%            -1 = absent circulant block.
%             0 to Z-1 = circulant shift.
%   Z      : Selected lifting factor.
%   info   : Search statistics.
%
% METHOD:
%   1. Enumerates feasible lifting factors.
%   2. Generates randomized regular protographs.
%   3. Assigns circulant shifts incrementally.
%   4. Checks the requested minimum girth.
%   5. Checks full row rank over GF(2).
%
% REPRODUCIBILITY:
%   This function does not reset the random-number generator.
%   Set rng(seed,'twister') in the calling script.
%
% LIMITATIONS:
%   The search is randomized and bounded. Failure to find a
%   matrix does not prove that no valid matrix exists.

    %% 1. SEARCH CONFIGURATION

    MAX_CODEWORD_LENGTH = 1000;

    MAX_PROTOTYPE_TRIALS = 60;

    MAX_CONFIGURATION_ATTEMPTS = 100;

    MAX_SHIFT_ASSIGNMENTS_PER_PROTOTYPE = 12;

    %% 2. INPUT VALIDATION

    inputs = [K, N, rowWeight, colWeight, minGirth];

    if ~isnumeric(inputs) || ~isreal(inputs) || ...
            any(~isfinite(inputs)) || ...
            any(inputs ~= floor(inputs))

        error('All inputs must be finite integers.');

    end

    if K <= 0 || N <= K
        error('Require 0 < K < N.');
    end

    if N > MAX_CODEWORD_LENGTH
        error('N exceeds the configured maximum of %d.', ...
            MAX_CODEWORD_LENGTH);
    end

    if rowWeight < 2 || colWeight < 2
        error('Both node degrees must be at least 2.');
    end

    if minGirth < 4 || mod(minGirth, 2) ~= 0
        error('minGirth must be an even integer >= 4.');
    end

    M = N - K;

    % Regular degree consistency.
    if N * colWeight ~= M * rowWeight
        error(['Invalid degree combination. ', ...
            'Require N*colWeight = (N-K)*rowWeight.']);
    end

    %% 3. ENUMERATE FEASIBLE LIFTING FACTORS

    possibleZ = divisors(gcd(M, N));
    possibleZ = sort(possibleZ, 'descend');

    feasibleZ = [];

    for z = possibleZ

        MbCandidate = M / z;
        NbCandidate = N / z;

        if rowWeight <= NbCandidate && ...
                colWeight <= MbCandidate

            feasibleZ(end + 1) = z; %#ok<AGROW>

        end
    end

    if isempty(feasibleZ)
        error('No feasible lifting factor was found.');
    end

    fprintf('\n========== QC-LDPC GENERATION ==========\n');

    fprintf('K: %d\n', K);
    fprintf('N: %d\n', N);
    fprintf('M: %d\n', M);

    fprintf('Required row weight: %d\n', rowWeight);
    fprintf('Required column weight: %d\n', colWeight);
    fprintf('Required minimum girth: %d\n', minGirth);

    fprintf('Feasible lifting factors: ');
    fprintf('%d ', feasibleZ);
    fprintf('\n');

    %% 4. INITIALIZE SEARCH INFORMATION

    info.success = false;
    info.liftingFactor = NaN;
    info.protographTrials = 0;
    info.shiftAssignments = 0;
    info.rank = NaN;

    %% 5. SEARCH OVER FEASIBLE LIFTING FACTORS

    for zIndex = 1:numel(feasibleZ)

        Zcandidate = feasibleZ(zIndex);

        Mb = M / Zcandidate;
        Nb = N / Zcandidate;

        fprintf('\nTrying Z = %d, protograph = %d x %d\n', ...
            Zcandidate, Mb, Nb);

        %% Try multiple protograph topologies.

        for protoTrial = 1:MAX_PROTOTYPE_TRIALS

            info.protographTrials = ...
                info.protographTrials + 1;

            %% 5.1 Generate a regular protograph.

            base = generateRegularProtograph( ...
                Mb, Nb, rowWeight, colWeight, ...
                MAX_CONFIGURATION_ATTEMPTS);

            if isempty(base)
                continue;
            end

            [edgeRows, edgeCols] = find(base == 0);

            numEdges = numel(edgeRows);

            %% 5.2 Try different shift assignments.

            for shiftTrial = 1: ...
                    MAX_SHIFT_ASSIGNMENTS_PER_PROTOTYPE

                info.shiftAssignments = ...
                    info.shiftAssignments + 1;

                [shiftsCandidate, success] = ...
                    assignShiftsIncrementally( ...
                    base, edgeRows, edgeCols, ...
                    Zcandidate, minGirth);

                if ~success
                    continue;
                end

                %% 5.3 Final minimum-girth validation.

                if ~checkQCLDPCMinimumGirth( ...
                        shiftsCandidate, Zcandidate, minGirth)

                    continue;
                end

                %% 5.4 Construct lifted matrix.

                Hcandidate = buildLiftedMatrix( ...
                    shiftsCandidate, Zcandidate);

                %% 5.5 Check full row rank over GF(2).

                candidateRank = rankGF2(Hcandidate);

                if candidateRank ~= M
                    continue;
                end

                %% 5.6 Candidate accepted.

                H = Hcandidate;
                shifts = shiftsCandidate;
                Z = Zcandidate;

                info.success = true;
                info.liftingFactor = Z;
                info.rank = candidateRank;
                info.protographTrial = protoTrial;
                info.shiftTrial = shiftTrial;
                info.protographDimensions = [Mb, Nb];
                info.numberOfEdges = numEdges;

                fprintf('\nValid QC-LDPC matrix found.\n');

                fprintf('Lifting factor: %d\n', Z);
                fprintf('Protograph dimensions: %d x %d\n', Mb, Nb);
                fprintf('Protograph trial: %d\n', protoTrial);
                fprintf('Shift assignment trial: %d\n', shiftTrial);
                fprintf('GF(2) rank: %d\n', candidateRank);

                fprintf('=======================================\n');

                return;

            end
        end
    end

    %% 6. SEARCH FAILURE

    error(['No valid QC-LDPC matrix found within the configured ', ...
        'search limits. Tried %d protographs and %d shift assignments. ', ...
        'This does not prove that no valid matrix exists. ', ...
        'Consider increasing the search limits or changing ', ...
        'the degree parameters.'], ...
        info.protographTrials, info.shiftAssignments);

end


%==================================================================
% Generate a randomized regular bipartite protograph.
%==================================================================
function base = generateRegularProtograph( ...
    Mb, Nb, rowWeight, colWeight, maxAttempts)

    base = [];

    numEdges = Mb * rowWeight;

    if numEdges ~= Nb * colWeight
        return;
    end

    % Each check node appears rowWeight times.
    checkStubs = repelem((1:Mb)', rowWeight);

    % Each variable node appears colWeight times.
    variableStubs = repelem((1:Nb)', colWeight);

    for attempt = 1:maxAttempts

        % Randomly match variable-node stubs to check-node stubs.
        variablePermutation = variableStubs(randperm(numEdges));

        edgePairs = [checkStubs, variablePermutation];

        % Reject parallel edges in the protograph.
        if size(unique(edgePairs, 'rows'), 1) ~= numEdges
            continue;
        end

        base = -ones(Mb, Nb);

        linearIndices = sub2ind( ...
            [Mb, Nb], edgePairs(:,1), edgePairs(:,2));

        base(linearIndices) = 0;

        % Verify the requested degrees.
        if all(sum(base == 0, 2) == rowWeight) && ...
                all(sum(base == 0, 1) == colWeight)

            return;

        end
    end

    % No simple regular protograph found within the attempt budget.
    base = [];

end


%==================================================================
% Assign shifts incrementally while preventing short cycles.
%==================================================================
function [shifts, success] = assignShiftsIncrementally( ...
    base, edgeRows, edgeCols, Z, minGirth)

    shifts = -ones(size(base));

    success = false;

    numEdges = numel(edgeRows);

    % Randomize edge assignment order.
    edgeOrder = randperm(numEdges);

    for position = 1:numEdges

        edgeIndex = edgeOrder(position);

        r = edgeRows(edgeIndex);
        c = edgeCols(edgeIndex);

        % Try shift values in a random order.
        candidateShifts = randperm(Z) - 1;

        accepted = false;

        for s = candidateShifts

            shifts(r,c) = s;

            % A partial protograph is a subgraph of the final one.
            % Therefore, any already-created forbidden cycle
            % cannot disappear when more edges are added.
            if minGirth == 4 || ...
                    checkQCLDPCMinimumGirth(shifts, Z, minGirth)

                accepted = true;
                break;

            end

            % Reject this shift and try another.
            shifts(r,c) = -1;

        end

        if ~accepted

            % This shift-assignment attempt has reached a dead end.
            shifts = [];
            return;

        end
    end

    % Every protograph edge has received a valid shift.
    success = true;

end


%==================================================================
% Construct the lifted sparse parity-check matrix.
%==================================================================
function H = buildLiftedMatrix(shifts, Z)

    [Mb, Nb] = size(shifts);

    [edgeRows, edgeCols] = find(shifts >= 0);

    numEdges = numel(edgeRows);

    totalOnes = numEdges * Z;

    rowIndices = zeros(totalOnes, 1);
    colIndices = zeros(totalOnes, 1);

    position = 1;

    z = (0:Z-1)';

    for e = 1:numEdges

        r = edgeRows(e);
        c = edgeCols(e);

        s = shifts(r,c);

        rows = (r-1)*Z + z + 1;
        cols = (c-1)*Z + mod(z+s, Z) + 1;

        indices = position:(position+Z-1);

        rowIndices(indices) = rows;
        colIndices(indices) = cols;

        position = position + Z;

    end

    H = sparse(rowIndices, colIndices, 1, Mb*Z, Nb*Z);

end


%==================================================================
% Calculate matrix rank over GF(2).
%==================================================================
function r = rankGF2(H)

    A = logical(full(H));

    [m, n] = size(A);

    r = 0;

    for col = 1:n

        if r == m
            break;
        end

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

    end

end


%==================================================================
% Find positive integer divisors.
%==================================================================
function d = divisors(n)

    d = find(mod(n, 1:n) == 0);

end
