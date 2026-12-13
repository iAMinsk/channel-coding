
function plotLDPCConvergence(trace,codeName)

% Plot LDPC decoder convergence measurements.

    if nargin < 2 || isempty(codeName)
        codeName = 'LDPC';
    end

    requiredFields = {'iteration', ...
                      'syndromeWeight', ...
                      'meanAbsLLR', ...
                      'hardDecisionChanges'};

    for i = 1:numel(requiredFields)

        if ~isfield(trace,requiredFields{i})
            error('Missing convergence field: %s', ...
                requiredFields{i});
        end

    end

    it = trace.iteration;

    figure('Name',[codeName ' Convergence'], ...
        'Color','w', ...
        'Position',[100 100 900 750]);

    tiledlayout(3,1,'TileSpacing','compact');

    %% SYNDROME WEIGHT

    nexttile;

    stairs(it,trace.syndromeWeight,'-o', ...
        'LineWidth',1.5, ...
        'MarkerSize',5);

    hold on;

    plot(it,zeros(size(it)),'k--');

    ylabel('Syndrome weight');

    title('Unsatisfied Parity Checks');

    grid on;
    grid minor;

    xlim([0 max(1,it(end))]);

    hold off;

    %% MEAN ABSOLUTE LLR

    nexttile;

    plot(it,trace.meanAbsLLR,'-s', ...
        'LineWidth',1.5, ...
        'MarkerSize',5);

    xlabel('Decoding iteration');

    ylabel('Mean |LLR|');

    title('Average Bit Confidence');

    grid on;
    grid minor;

    xlim([0 max(1,it(end))]);

    %% HARD DECISION CHANGES

    nexttile;

    stairs(it,trace.hardDecisionChanges,'-d', ...
        'LineWidth',1.5, ...
        'MarkerSize',5);

    xlabel('Decoding iteration');

    ylabel('Changed bits');

    title('Hard Decision Changes');

    grid on;
    grid minor;

    xlim([0 max(1,it(end))]);

    %% OVERALL TITLE

    if trace.converged

        resultText = sprintf('Converged after %d iterations', ...
            trace.iterations);

    else

        resultText = sprintf('Did not converge after %d iterations', ...
            trace.iterations);

    end

    sgtitle(sprintf('%s: %s',codeName,resultText));

end
