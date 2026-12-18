function isValid = checkQCLDPCMinimumGirth(shifts, Z, minGirth)
% checkQCLDPCMinimumGirth
% Checks whether a QC-LDPC candidate satisfies a minimum girth.
%
% OUTPUT:
%   isValid : True if the candidate has girth >= minGirth.

    if ~isscalar(minGirth) || ~isreal(minGirth) || ...
       ~isfinite(minGirth) || minGirth < 4 || ...
       minGirth ~= floor(minGirth)

        error('minGirth must be an integer >= 4.');
    end

    % A bipartite Tanner graph cannot have odd-length cycles.
    % Check only the even cycle lengths below the requested girth.

    isValid = true;

    for cycleLength = 4:2:(minGirth - 2)

        if checkQCLDPCGirth(shifts, Z, cycleLength)

            isValid = false;
            return;

        end
    end
end
