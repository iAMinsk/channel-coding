

function [H, shifts, delays] = makeSCLDPC(L,Z)

    if nargin < 1 || isempty(L)
        L = 8;
    end

    if nargin < 2 || isempty(Z)
        Z = 16;
    end

    if ~isscalar(L) || L < 2 || L ~= fix(L)
        error('L must be an integer greater than or equal to 2.');
    end

    % The current shift table was designed specifically for Z = 16.
    if Z ~= 16
        error(['The current SC-LDPC shift table requires Z = 16. ', ...
               'A different lifting factor requires a new shift design.']);
    end


    %% BASE PROTOGRAPH PARAMETERS

    shifts = [
        11 10  6  2  8 12
        13  4 12  1 15 15
        10  4 11  4  9  5
    ];

    % Edge-spreading delays
    delays = [
        0 0 1 1 2 2
        1 2 2 0 0 1
        2 1 0 2 1 0
    ];

    [mb,nb] = size(shifts);

    memory = max(delays(:));

    %% MATRIX DIMENSIONS

    numVariableSections = L;

    numCheckSections = L + memory;

    numRows = numCheckSections*mb*Z;

    numCols = numVariableSections*nb*Z;

    % Sparse allocation reduces memory usage.
    H = sparse(numRows,numCols);

    I = speye(Z);

    %% SC-LDPC MATRIX CONSTRUCTION

    for t = 0:L-1

        for r = 1:mb

            for c = 1:nb

                % Spatial position of the connected check group
                checkSection = t + delays(r,c);

                % Row indices of the check-node circulant
                rowStart = (checkSection*mb + r-1)*Z + 1;

                rowIndices = rowStart:rowStart+Z-1;

                % Column indices of the variable-node circulant
                colStart = (t*nb + c-1)*Z + 1;

                colIndices = colStart:colStart+Z-1;

                % Circulant permutation matrix
                P = circshift(I,[0 shifts(r,c)]);

                H(rowIndices,colIndices) = P;

            end

        end

    end

    %% DEGREE VALIDATION

    columnDegrees = full(sum(H,1));

    rowDegrees = full(sum(H,2));

    % Every variable node must have degree 3.
    assert(all(columnDegrees==3), ...
        'SC-LDPC variable-node degree validation failed.');

    % Terminated check nodes have degrees from 1 to 6.
    % For this particular construction, their minimum degree is 2.
    assert(all(rowDegrees>=1 & rowDegrees<=6), ...
        'SC-LDPC check-node degree validation failed.');

    %% FOUR-CYCLE VALIDATION

    % Two check nodes sharing more than one variable node
    % would form a 4-cycle.

    sharedVariables = H*H.';

    sharedVariables = sharedVariables - ...
        spdiags(diag(sharedVariables),0,numRows,numRows);

    if any(nonzeros(sharedVariables)>1)

        error(['The selected SC-LDPC construction contains ', ...
            'a 4-cycle. Check the shift and delay tables.']);

    end

    %% DISPLAY CONSTRUCTION INFORMATION

    fprintf('\n========== SC-LDPC CONSTRUCTION ==========\n');

    fprintf('Variable sections: %d\n',L);
    fprintf('Check sections: %d\n',numCheckSections);
    fprintf('Coupling memory: %d\n',memory);
    fprintf('Lifting factor: %d\n',Z);

    fprintf('H dimensions: %d x %d\n',numRows,numCols);

    fprintf('Variable-node degree: 3\n');

    fprintf('Minimum check-node degree: %d\n',min(rowDegrees));

    fprintf('Maximum check-node degree: %d\n',max(rowDegrees));

    fprintf('Four-cycle check: passed\n');

end
