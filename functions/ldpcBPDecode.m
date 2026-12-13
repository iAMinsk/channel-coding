
function [decodedWord,converged,iterations,llrHistory,trace] = ...
    ldpcBPDecode(channelLLR,H,decoder,maxIterations)

% LDPC Sum-Product Belief Propagation Decoder.
%
% Positive LLR favors bit 0.
% Negative LLR favors bit 1.
%
% Optional outputs:
% llrHistory: posterior LLR values after each iteration.
% trace: convergence measurements.

    Lch = channelLLR(:);

    [~,numVars] = size(H);

    numEdges = length(decoder.edgeVars);

    if numel(Lch) ~= numVars
        error('Channel LLR dimensions do not match H.');
    end

    if ~isscalar(maxIterations) || ...
            maxIterations < 1 || ...
            maxIterations ~= fix(maxIterations)

        error('maxIterations must be a positive integer.');

    end

    %% OPTIONAL HISTORY ALLOCATION

    trackLLR = nargout >= 4;

    trackConvergence = nargout >= 5;

    if trackLLR

        llrHistory = zeros(numVars,maxIterations+1);

        % Iteration zero: channel LLR
        llrHistory(:,1) = Lch;

    else

        llrHistory = [];

    end

    %% INITIALIZATION

    % Variable-to-check messages
    q = Lch(decoder.edgeVars);

    % Check-to-variable messages
    rMsg = zeros(numEdges,1);

    converged = false;

    iterations = 0;

    previousHardDecision = double(Lch<0);

    decodedWord = previousHardDecision.';

    %% CONVERGENCE TRACE INITIALIZATION

    if trackConvergence

        trace.syndromeWeight = zeros(maxIterations+1,1);

        trace.meanAbsLLR = zeros(maxIterations+1,1);

        trace.hardDecisionChanges = zeros(maxIterations+1,1);

        % Initial state before any iteration
        initialSyndrome = mod(H*previousHardDecision,2);

        trace.syndromeWeight(1) = nnz(initialSyndrome);

        trace.meanAbsLLR(1) = mean(abs(Lch));

        trace.hardDecisionChanges(1) = 0;

    else

        trace = [];

    end

    %% ITERATIVE BELIEF PROPAGATION

    for iter = 1:maxIterations

        %% CHECK NODE UPDATE

        for i = 1:length(decoder.checkEdges)

            idx = decoder.checkEdges{i};

            t = tanh(q(idx)/2);

            for a = 1:length(idx)

                other = [1:a-1, a+1:length(idx)];

                productValue = prod(t(other));

                % Numerical stability
                productValue = max(min(productValue,1-1e-12), ...
                    -1+1e-12);

                rMsg(idx(a)) = 2*atanh(productValue);

            end

        end

        %% VARIABLE NODE UPDATE

        posterior = Lch;

        for j = 1:numVars

            idx = decoder.varEdges{j};

            if ~isempty(idx)

                posterior(j) = Lch(j)+sum(rMsg(idx));

                % Extrinsic variable-to-check messages
                q(idx) = posterior(j)-rMsg(idx);

            end

        end

        %% LLR HISTORY

        if trackLLR

            llrHistory(:,iter+1) = posterior;

        end

        %% HARD DECISION

        currentHardDecision = double(posterior<0);

        decodedWord = currentHardDecision.';

        %% SYNDROME

        syndrome = mod(H*currentHardDecision,2);

        syndromeWeight = nnz(syndrome);

        iterations = iter;

        %% CONVERGENCE MEASUREMENTS

        if trackConvergence

            trace.syndromeWeight(iter+1) = syndromeWeight;

            trace.meanAbsLLR(iter+1) = mean(abs(posterior));

            trace.hardDecisionChanges(iter+1) = ...
                sum(currentHardDecision~=previousHardDecision);

        end

        %% EARLY STOPPING

        if syndromeWeight==0

            converged = true;

            break;

        end

        previousHardDecision = currentHardDecision;

    end

    %% TRIM UNUSED HISTORY

    if trackLLR

        llrHistory = llrHistory(:,1:iterations+1);

    end

    if trackConvergence

        trace.iteration = (0:iterations).';

        trace.syndromeWeight = ...
            trace.syndromeWeight(1:iterations+1);

        trace.meanAbsLLR = ...
            trace.meanAbsLLR(1:iterations+1);

        trace.hardDecisionChanges = ...
            trace.hardDecisionChanges(1:iterations+1);

        trace.converged = converged;

        trace.iterations = iterations;

    end

end
