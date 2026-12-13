function [Hsys,Gsys,permSys,r] = ...
    systematicizeParityCheck(H)

    % Gaussian elimination over GF(2), with column pivoting.
    %
    % The function supports rank-deficient H matrices too.
    %
    % The final systematic parity-check structure is:
    %
    %       Hsys ~ [ A  I ]
    %
    % and the generator matrix is:
    %
    %       Gsys = [ I  A' ]

    B = logical(mod(H,2));

    [m,n] = size(B);

    colPerm = 1:n;

    r = 0;

    for p = 1:min(m,n)

        % Find the next nonzero pivot

        [rr,cc] = find(B(p:m,p:n),1,'first');

        if isempty(rr)
            break;
        end

        rr = rr+p-1;
        cc = cc+p-1;

        % Exchange rows

        if rr ~= p

            B([p rr],:) = B([rr p],:);

        end

        % Exchange columns and update permutation

        if cc ~= p

            B(:,[p cc]) = B(:,[cc p]);

            colPerm([p cc]) = colPerm([cc p]);

        end

        % Eliminate pivot column over GF(2)

        for i = 1:m

            if i~=p && B(i,p)

                B(i,:) = xor(B(i,:),B(p,:));

            end

        end

        r = r+1;

    end

    % Actual number of independent parity checks

    k = n-r;

    % Reorder columns so that information bits are first

    permSys = [colPerm(r+1:end),colPerm(1:r)];

    % Obtain A from the reduced matrix

    A = double(B(1:r,r+1:n));

    % Systematic parity-check matrix in the new bit ordering

    Hsys = H(:,permSys);

    % Systematic generator matrix

    Gsys = [eye(k),A.'];

    % Verification

    if any(any(mod(Hsys*Gsys.',2)))

        error('Invalid LDPC generator matrix.');

    end

end
