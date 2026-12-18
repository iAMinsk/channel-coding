function [decodedWord, converged, iterations, llrHistory, trace] = ...
    ldpcBPDecode(channelLLR, H, decoder, maxIterations)
% ldpcBPDecode
% Sum-product belief-propagation decoder for binary LDPC codes.
%
% INPUTS:
%   channelLLR    : Channel LLR values. Positive favors bit 0;
%                   negative favors bit 1.
%   H             : Sparse binary parity-check matrix.
%   decoder       : Structure returned by buildLDPCDecoder.
%   maxIterations : Maximum number of BP iterations.
%
% OUTPUTS:
%   decodedWord : Final hard-decision codeword (row vector).
%   converged   : True if all parity checks are satisfied.
%   iterations  : Number of iterations actually performed.
%   llrHistory  : Posterior LLRs for every variable node.
%                 Column 1 is the initial channel LLR.
%   trace       : Convergence information, including per-bit
%                 hard-decision histories and flip counts.
%
% The decoder uses the sum-product algorithm and stops early
% when the syndrome becomes zero.

    %% 1. INPUT VALIDATION

    Lch = channelLLR(:);

    [numChecks, numVars] = size(H);

    numEdges = numel(decoder.edgeVars);

    if numel(Lch) ~= numVars
        error('Channel LLR dimensions do not match H.');
    end

    if ~isscalar(maxIterations) || ...
            ~isfinite(maxIterations) || ...
            maxIterations < 1 || ...
            maxIterations ~= fix(maxIterations)

        error('maxIterations must be a positive integer.');
    end

    %% 2. OPTIONAL HISTORY ALLOCATION

    trackLLR = nargout >= 4;
    trackTrace = nargout >= 5;

    if trackLLR
        llrHistory = zeros(numVars, maxIterations + 1);
        llrHistory(:, 1) = Lch;
    else
        llrHistory = [];
    end

    %% 3. INITIALIZATION

    % Variable-to-check messages.
    q = Lch(decoder.edgeVars);

    % Check-to-variable messages.
    rMsg = zeros(numEdges, 1);

    % Initial hard decision from the channel observations.
    previousHardDecision = double(Lch < 0);

    decodedWord = previousHardDecision.';

    converged = false;
    iterations = 0;

    %% 4. INITIALIZE CONVERGENCE TRACE

    if trackTrace

        trace.syndromeWeight = zeros(maxIterations + 1, 1);
        trace.meanAbsLLR = zeros(maxIterations + 1, 1);
        trace.hardDecisionChanges = zeros(maxIterations + 1, 1);

        % Each column represents one decoding state.
        % Column 1 is iteration zero.
        trace.hardDecisionHistory = ...
            zeros(numVars, maxIterations + 1);

        trace.hardDecisionHistory(:, 1) = ...
            previousHardDecision;

        initialSyndrome = mod(H * previousHardDecision, 2);

        trace.syndromeWeight(1) = nnz(initialSyndrome);
        trace.meanAbsLLR(1) = mean(abs(Lch));
        trace.hardDecisionChanges(1) = 0;

    else
        trace = [];
    end

    %% 5. ITERATIVE BELIEF PROPAGATION

    for iter = 1:maxIterations

        %% CHECK NODE UPDATE

        for i = 1:numel(decoder.checkEdges)

            idx = decoder.checkEdges{i};

            t = tanh(q(idx) / 2);

            for a = 1:numel(idx)

                other = [1:a-1, a+1:numel(idx)];

                productValue = prod(t(other));

                % Avoid numerical overflow in atanh.
                productValue = max(min(productValue, 1 - 1e-12), ...
                    -1 + 1e-12);

                rMsg(idx(a)) = 2 * atanh(productValue);

            end
        end

        %% VARIABLE NODE UPDATE

        posterior = Lch;

        for j = 1:numVars

            idx = decoder.varEdges{j};

            if ~isempty(idx)

                posterior(j) = Lch(j) + sum(rMsg(idx));

                % Extrinsic variable-to-check messages.
                q(idx) = posterior(j) - rMsg(idx);

            end
        end

        %% STORE POSTERIOR LLR HISTORY

        if trackLLR
            llrHistory(:, iter + 1) = posterior;
        end

        %% HARD DECISION

        currentHardDecision = double(posterior < 0);

        decodedWord = currentHardDecision.';

        %% SYNDROME

        syndrome = mod(H * currentHardDecision, 2);

        syndromeWeight = nnz(syndrome);

        iterations = iter;

        %% CONVERGENCE TRACE

        if trackTrace

            trace.syndromeWeight(iter + 1) = syndromeWeight;

            trace.meanAbsLLR(iter + 1) = mean(abs(posterior));

            trace.hardDecisionChanges(iter + 1) = ...
                nnz(currentHardDecision ~= previousHardDecision);

            trace.hardDecisionHistory(:, iter + 1) = ...
                currentHardDecision;

        end

        %% EARLY STOPPING

        if syndromeWeight == 0

            converged = true;
            break;

        end

        previousHardDecision = currentHardDecision;

    end

    %% 6. TRIM UNUSED HISTORY

    if trackLLR
        llrHistory = llrHistory(:, 1:iterations + 1);
    end

    if trackTrace

        trace.iteration = (0:iterations).';

        trace.syndromeWeight = ...
            trace.syndromeWeight(1:iterations + 1);

        trace.meanAbsLLR = ...
            trace.meanAbsLLR(1:iterations + 1);

        trace.hardDecisionChanges = ...
            trace.hardDecisionChanges(1:iterations + 1);

        trace.hardDecisionHistory = ...
            trace.hardDecisionHistory(:, 1:iterations + 1);

        % Number of decision changes for each individual bit.
        trace.bitFlipCount = ...
            sum(diff(trace.hardDecisionHistory, 1, 2) ~= 0, 2);

        % Bits whose decisions changed at least once.
        trace.unstableBitIndices = ...
            find(trace.bitFlipCount > 0);

        % Bits whose decisions changed more than once.
        trace.multipleFlipBitIndices = ...
            find(trace.bitFlipCount > 1);

        trace.converged = converged;
        trace.iterations = iterations;

    end

end
