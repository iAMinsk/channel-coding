function [decodedData,correctedWord,syndrome,correctedIndex] = ...
    decodeHammingBlock(receivedWord,H)

    receivedWord = mod(double(receivedWord(:).'),2);

    [m,n] = size(H);

    k = n-m;

    % Syndrome calculation

    syndrome = mod(H*receivedWord.',2);

    correctedWord = receivedWord;

    correctedIndex = [];

    % Zero syndrome means that all parity checks are satisfied.

    if any(syndrome)

        % Search for a column of H equal to the syndrome.

        matches = all(H==repmat(syndrome,1,n),1);

        idx = find(matches,1,'first');

        if ~isempty(idx)

            % Flip the erroneous bit.

            correctedWord(idx) = 1-correctedWord(idx);

            correctedIndex = idx;

        end

    end

    % Extract systematic information bits

    decodedData = correctedWord(1:k);

end