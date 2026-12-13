function [H, shifts] = makeQCLDPC(Z, shifts)
% MAKEQCLDPC Construct a QC-LDPC parity-check matrix by circulant lifting.
%
% Inputs:
%   Z       - Circulant lifting factor. Default: 16.
%   shifts  - Optional integer exponent matrix.
%             Each entry specifies the cyclic shift of one Z-by-Z
%             circulant permutation matrix.
%
% Outputs:
%   H       - Sparse binary QC-LDPC parity-check matrix.
%   shifts  - Exponent matrix after reduction modulo Z.
%
% The default exponent matrix defines a 3-by-6 regular protograph.
% Its variable-node degree is 3 and its check-node degree is 6.
%
% The default exponent matrix is 4-cycle-free for Z >= 14.
% For a custom exponent matrix, the function checks the 4-cycle condition.

    %% 1. Default parameters

    if nargin < 1 || isempty(Z)
        Z = 16;
    end

    if ~isscalar(Z) || ~isnumeric(Z) || ...
            ~isfinite(Z) || Z < 2 || Z ~= fix(Z)
        error('Z must be an integer greater than or equal to 2.');
    end

    useDefaultShifts = (nargin < 2 || isempty(shifts));

    if useDefaultShifts
        shifts = [
            11 10  6  2  8 12
            13  4 12  1 15 15
            10  4 11  4  9  5
        ];

        if Z < 14
            error(['The default shift matrix is guaranteed to be ', ...
                   '4-cycle-free only for Z >= 14. ', ...
                   'Use Z >= 14 or provide a separately designed ', ...
                   'custom shift matrix.']);
        end
    end

    %% 2. Validate the exponent matrix

    if ~isnumeric(shifts) || ~ismatrix(shifts) || isempty(shifts)
        error('shifts must be a nonempty numeric matrix.');
    end

    if any(~isfinite(shifts(:))) || ...
            any(shifts(:) ~= fix(shifts(:)))
        error('All entries of shifts must be finite integers.');
    end

    % Circulant shifts are defined modulo Z.
    shifts = mod(shifts, Z);

    [mb, nb] = size(shifts);

    %% 3. Check for 4-cycles in the QC protograph lifting

    % For two distinct block rows and two distinct block columns,
    % a 4-cycle exists if the alternating sum of exponents is
    % congruent to zero modulo Z.

    for r1 = 1:mb-1
        for r2 = r1+1:mb
            for c1 = 1:nb-1
                for c2 = c1+1:nb

                    delta = shifts(r1,c1) - shifts(r1,c2) ...
                          - shifts(r2,c1) + shifts(r2,c2);

                    if mod(delta, Z) == 0
                        error(['The supplied exponent matrix produces ', ...
                               'a 4-cycle for this lifting factor. ', ...
                               'Change the shifts or choose another Z.']);
                    end
                end
            end
        end
    end

    %% 4. Construct the sparse lifted matrix

    H = sparse(mb*Z, nb*Z);

    rowBase = 1:Z;
    identityColumns = 1:Z;

    for r = 1:mb

        rowIndices = (r-1)*Z + rowBase;

        for c = 1:nb

            colIndices = (c-1)*Z + identityColumns;

            shift = shifts(r,c);

            % Equivalent to circshift(eye(Z), [0 shift]),
            % but constructed directly as a sparse permutation matrix.
            shiftedColumns = mod((0:Z-1) + shift, Z) + 1;

            P = sparse(1:Z, shiftedColumns, ones(1,Z), Z, Z);

            H(rowIndices, colIndices) = P;

        end
    end

    %% 5. Validate matrix dimensions and node degrees

    columnDegrees = full(sum(H,1));
    rowDegrees = full(sum(H,2));

    expectedColumnDegree = mb;
    expectedRowDegree = nb;

    if any(columnDegrees ~= expectedColumnDegree)
        error('QC-LDPC variable-node degree validation failed.');
    end

    if any(rowDegrees ~= expectedRowDegree)
        error('QC-LDPC check-node degree validation failed.');
    end

    %% 6. Display construction information

    fprintf('\n========== QC-LDPC CONSTRUCTION ==========\n');

    fprintf('Lifting factor Z: %d\n', Z);
    fprintf('Protograph dimensions: %d x %d\n', mb, nb);
    fprintf('H dimensions: %d x %d\n', size(H,1), size(H,2));
    fprintf('Variable-node degree: %d\n', expectedColumnDegree);
    fprintf('Check-node degree: %d\n', expectedRowDegree);
    fprintf('4-cycle validation: passed\n');

end
