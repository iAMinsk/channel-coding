function decoder = buildLDPCDecoder(H)

    [checkIndex,varIndex] = find(H);

    numEdges = length(checkIndex);

    checkEdges = cell(size(H,1),1);

    varEdges = cell(size(H,2),1);

    for e = 1:numEdges

        i = checkIndex(e);

        j = varIndex(e);

        checkEdges{i} = [checkEdges{i},e];

        varEdges{j} = [varEdges{j},e];

    end

    decoder.checkEdges = checkEdges;

    decoder.varEdges = varEdges;

    decoder.edgeVars = varIndex;

end
