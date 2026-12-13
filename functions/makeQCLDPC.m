function [H,shifts] = makeQCLDPC()

    % Expansion factor

    Z = 16;

    % Each entry represents the cyclic shift of a
    % Z-by-Z identity matrix.
    %
    % This shift table is designed for Z = 16.

    shifts = [
        11 10  6  2  8 12
        13  4 12  1 15 15
        10  4 11  4  9  5
    ];

    [mb,nb] = size(shifts);

    H = zeros(mb*Z,nb*Z);

    I = eye(Z);

    for i = 1:mb

        rows = (i-1)*Z + (1:Z);

        for j = 1:nb

            cols = (j-1)*Z + (1:Z);

            shift = shifts(i,j);

            % Construct a circulant permutation matrix

            H(rows,cols) = circshift(I,[0 shift]);

        end

    end

    % Check regularity

    assert(all(sum(H,1)==3));
    assert(all(sum(H,2)==6));

    % Check the QC shift condition for absence of 4-cycles

    if qcHasFourCycles(shifts,Z)
        error('The selected QC shifts produce a 4-cycle.');
    end

end

function result = qcHasFourCycles(S,Z)

    [m,n] = size(S);

    result = false;

    for r1 = 1:m-1

        for r2 = r1+1:m

            for c1 = 1:n-1

                for c2 = c1+1:n

                    delta = S(r1,c1)-S(r1,c2) ...
                          -S(r2,c1)+S(r2,c2);

                    if mod(delta,Z)==0

                        result = true;

                        return;

                    end

                end

            end

        end

    end

end