function [H, shifts, delays] = makeSCLDPC(L, Z, shifts, delays)
% MAKESCLDPC Construct a terminated spatially-coupled QC-LDPC matrix.
%
% Inputs:
%   L       - Number of variable-node spatial sections. Default: 8.
%   Z       - Circulant lifting factor. Default: 16.
%   shifts  - Optional integer exponent matrix.
%   delays  - Optional nonnegative integer edge-delay matrix.
%
% Outputs:
%   H       - Sparse binary terminated SC-LDPC parity-check matrix.
%   shifts  - Circulant exponents reduced modulo Z.
%   delays  - Edge-spreading delay matrix.
%
% Construction:
%   1. Start from a QC-LDPC protograph.
%   2. Spread its edges over spatial sections using delays.
%   3. Lift each nonzero protograph entry into a Z-by-Z
%      circulant permutation matrix.
%   4. Terminate the coupled chain.
%
% The default shift/delay pair is designed for Z >= 14.
% Custom matrices are checked for dimensions, degrees, and 4-cycles.

    %% 1. Default parameters

    if nargin < 1 || isempty(L)
        L = 8;
    end

    if nargin < 2 || isempty(Z)
        Z = 16;
    end

    if ~isscalar(L) || ~isnumeric(L) || ...
            ~isfinite(L) || L < 2 || L ~= fix(L)
        error('L must be an integer greater than or equal to 2.');
    end

    if ~isscalar(Z) || ~isnumeric(Z) || ...
            ~isfinite(Z) || Z < 2 || Z ~= fix(Z)
        error('Z must be an integer greater than or equal to 2.');
    end

    useDefaultDesign = ...
        (nargin < 3 || isempty(shifts)) && ...
        (nargin < 4 || isempty(delays));

    if nargin < 3 || isempty(shifts)
        shifts = [
            11 10  6  2  8 12
            13  4 12  1 15 15
            10  4 11  4  9  5
        ];
    end

    if nargin < 4 || isempty(delays)
        delays = [
            0 0 1 1 2 2
            1 2 2 0 0 1
            2 1 0 2 1 0
        ];
    end

    if useDefaultDesign && Z < 14
        error(['The default shift/delay design is guaranteed to be ', ...
               '4-cycle-free for Z >= 14. ', ...
               'For smaller Z, provide a separately designed ', ...
               'shift matrix and delay matrix.']);
    end

    %% 2. Validate the protograph parameters

    if ~isnumeric(shifts) || ~ismatrix(shifts) || isempty(shifts)
        error('shifts must be a nonempty numeric matrix.');
    end

    if ~isnumeric(delays) || ~ismatrix(delays) || isempty(delays)
        error('delays must be a nonempty numeric matrix.');
    end

    if ~isequal(size(shifts), size(delays))
        error('shifts and delays must have identical dimensions.');
    end

    if any(~isfinite(shifts(:))) || ...
            any(shifts(:) ~= fix(shifts(:)))
        error('All shift values must be finite integers.');
    end

    if any(~isfinite(delays(:))) || ...
            any(delays(:) < 0) || ...
            any(delays(:) ~= fix(delays(:)))
        error('All delay values must be nonnegative integers.');
    end

    % Normalize shifts to the selected lifting factor.
    shifts = mod(shifts, Z);

    [mb, nb] = size(shifts);

    %% 3. Determine coupling memory and matrix dimensions

    memory = max(delays(:));

    numVariableSections = L;
    numCheckSections = L + memory;

    numRows = numCheckSections * mb * Z;
    numCols = numVariableSections * nb * Z;

    % Sparse allocation is important for large SC-LDPC matrices.
    H = sparse(numRows, numCols);

    %% 4. Check the SC protograph for 4-cycles

    % A potential 4-cycle requires:
    %   a) Two different protograph rows.
    %   b) Two different protograph columns.
    %   c) Zero alternating sum of delays.
    %   d) Zero alternating sum of shifts modulo Z.
    %   e) Both variable sections must exist in the finite chain.

    for r1 = 1:mb-1
        for r2 = r1+1:mb

            for c1 = 1:nb-1
                for c2 = c1+1:nb

                    delayDelta = delays(r1,c1) - delays(r1,c2) ...
                               - delays(r2,c1) + delays(r2,c2);

                    shiftDelta = shifts(r1,c1) - shifts(r1,c2) ...
                               - shifts(r2,c1) + shifts(r2,c2);

                    sectionOffset = delays(r1,c1) - delays(r1,c2);

                    sectionsExist = abs(sectionOffset) < L;

                    if delayDelta == 0 && ...
                            mod(shiftDelta,Z) == 0 && ...
                            sectionsExist

                        error(['The SC-LDPC shift/delay design produces ', ...
                               'a 4-cycle for the selected L and Z. ', ...
                               'Change the shift or delay matrices.']);
                    end
                end
            end
        end
    end

    %% 5. Construct the spatially-coupled matrix

    rowBase = 1:Z;
    identityColumns = 1:Z;

    for t = 0:L-1

        for r = 1:mb

            for c = 1:nb

                % Spatial position of the connected check group.
                checkSection = t + delays(r,c);

                % Check-node block indices.
                rowStart = (checkSection*mb + r-1)*Z + 1;
                rowIndices = rowStart:rowStart+Z-1;

                % Variable-node block indices.
                colStart = (t*nb + c-1)*Z + 1;
                colIndices = colStart:colStart+Z-1;

                shift = shifts(r,c);

                % Sparse circulant permutation matrix.
                shiftedColumns = mod((0:Z-1) + shift, Z) + 1;

                P = sparse(1:Z, shiftedColumns, ones(1,Z), Z, Z);

                H(rowIndices, colIndices) = P;

            end
        end
    end

    %% 6. Validate node degrees

    columnDegrees = full(sum(H,1));
    rowDegrees = full(sum(H,2));

    % Every variable node has one connection for each protograph row.
    if any(columnDegrees ~= mb)
        error('SC-LDPC variable-node degree validation failed.');
    end

    % Termination creates lower-degree check nodes at the chain edges.
    if any(rowDegrees < 1 | rowDegrees > nb)
        error('SC-LDPC check-node degree validation failed.');
    end

    %% 7. Validate the actual lifted matrix for 4-cycles

    % This is an independent matrix-level check.
    % An off-diagonal entry greater than one in H*H' means that
    % two check nodes share more than one variable node.

    sharedVariables = H * H.';

    sharedVariables = sharedVariables - ...
        spdiags(diag(sharedVariables), 0, numRows, numRows);

    if any(nonzeros(sharedVariables) > 1)
        error(['The constructed SC-LDPC matrix contains a 4-cycle. ', ...
               'Check the shift and delay matrices.']);
    end

    %% 8. Display construction information

    fprintf('\n========== SC-LDPC CONSTRUCTION ==========\n');

    fprintf('Variable sections: %d\n', L);
    fprintf('Check sections: %d\n', numCheckSections);
    fprintf('Coupling memory: %d\n', memory);
    fprintf('Lifting factor Z: %d\n', Z);

    fprintf('Protograph dimensions: %d x %d\n', mb, nb);
    fprintf('H dimensions: %d x %d\n', numRows, numCols);

    fprintf('Variable-node degree: %d\n', mb);
    fprintf('Minimum check-node degree: %d\n', min(rowDegrees));
    fprintf('Maximum check-node degree: %d\n', max(rowDegrees));

    fprintf('4-cycle validation: passed\n');

end
