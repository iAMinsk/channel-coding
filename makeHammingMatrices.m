function [H,G,P] = makeHammingMatrices(m)

    n = 2^m - 1;
    k = n - m;

    % Generate all nonzero binary m-tuples
    allTuples = dec2bin((2^m-1):-1:1,m)-'0';

    % Keep only tuples with Hamming weight >= 2
    weights = sum(allTuples,2);
    P = allTuples(weights>=2,:);

    % Systematic generator matrix
    G = [eye(k), P];

    % Parity-check matrix
    H = [P.', eye(m)];

    % Verify dimensions and orthogonality
    assert(isequal(size(P),[k,m]));
    assert(isequal(size(G),[k,n]));
    assert(isequal(size(H),[m,n]));
    assert(~any(any(mod(H*G.',2))));

end