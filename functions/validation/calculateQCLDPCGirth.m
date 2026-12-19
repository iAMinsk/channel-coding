function girth = calculateQCLDPCGirth(shifts, Z)
% calculateQCLDPCGirth
% Calculates the exact Tanner graph girth using shift sums.
%
% OUTPUT:
%   girth : Exact girth, or Inf if the graph is cycle-free.

    [Mb, Nb] = size(shifts);

    % Maximum possible length of a simple cycle in the lifted graph.
    maxCycleLength = (Mb + Nb) * Z;

    girth = Inf;

    for cycleLength = 4:2:maxCycleLength

        if checkQCLDPCGirth(shifts, Z, cycleLength)

            girth = cycleLength;
            return;

        end
    end
end
