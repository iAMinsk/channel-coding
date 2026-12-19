function showSCBlockMatrix(shifts, delays, L, Z)
% SHOWSCBLOCKMATRIX Display the spatially-coupled block structure.
%
% Inputs:
%   shifts  - Protograph exponent matrix.
%   delays  - Edge-spreading delay matrix.
%   L       - Number of variable-node sections.
%   Z       - Circulant lifting factor.
%
% Each displayed nonzero block is labelled P^s, where s is the
% circulant shift. Empty blocks represent all-zero matrices.

    if nargin < 4 || isempty(Z)
        Z = 16;
    end

    if nargin < 3 || isempty(L)
        L = 8;
    end

    if ~isequal(size(shifts),size(delays))
        error('shifts and delays must have identical dimensions.');
    end

    if L < 2 || L ~= fix(L)
        error('L must be an integer greater than or equal to 2.');
    end

    if Z < 2 || Z ~= fix(Z)
        error('Z must be an integer greater than or equal to 2.');
    end

    shifts = mod(shifts,Z);

    [mb,nb] = size(shifts);

    memory = max(delays(:));

    numCheckSections = L + memory;

    numBlockRows = numCheckSections*mb;
    numBlockCols = L*nb;

    figure('Color','w', ...
        'Name','SC-LDPC Spatial Block Structure');

    ax = axes();
    hold(ax,'on');

    % Draw the complete block grid.
    for r = 1:numBlockRows
        for c = 1:numBlockCols

            checkSection = floor((r-1)/mb);
            baseRow = mod(r-1,mb)+1;

            variableSection = floor((c-1)/nb);
            baseColumn = mod(c-1,nb)+1;

            expectedCheckSection = ...
                variableSection + delays(baseRow,baseColumn);

            if checkSection == expectedCheckSection

                shift = shifts(baseRow,baseColumn);

                rectangle(ax, ...
                    'Position',[c-0.5,r-0.5,1,1], ...
                    'FaceColor',[0.82 0.89 0.98], ...
                    'EdgeColor',[0.35 0.35 0.35], ...
                    'LineWidth',0.6);

                text(ax,c,r,sprintf('P^{%d}',shift), ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle', ...
                    'FontSize',8, ...
                    'FontWeight','bold', ...
                    'Interpreter','tex');

            else

                rectangle(ax, ...
                    'Position',[c-0.5,r-0.5,1,1], ...
                    'FaceColor','white', ...
                    'EdgeColor',[0.82 0.82 0.82], ...
                    'LineWidth',0.4);

            end
        end
    end

    % Separate variable sections.
    for t = 0:L
        x = t*nb + 0.5;

        plot(ax,[x x],[0.5 numBlockRows+0.5], ...
            'k--','LineWidth',1.0);
    end

    % Separate check sections.
    for s = 0:numCheckSections
        y = s*mb + 0.5;

        plot(ax,[0.5 numBlockCols+0.5],[y y], ...
            'k--','LineWidth',1.0);
    end

    % Label block columns and rows.
    xticks(ax,1:numBlockCols);
    yticks(ax,1:numBlockRows);

    xticklabels(ax,compose('%d',1:numBlockCols));
    yticklabels(ax,compose('%d',1:numBlockRows));

    xlim(ax,[0.5 numBlockCols+0.5]);
    ylim(ax,[0.5 numBlockRows+0.5]);

    set(ax,'YDir','reverse');
    axis(ax,'equal');
    box(ax,'on');

    xlabel(ax,'Variable-node block columns');
    ylabel(ax,'Check-node block rows');

    title(ax,sprintf(['SC-LDPC Block Structure ', ...
        '(L = %d, Z = %d, memory = %d)'],L,Z,memory));

    hold(ax,'off');

end
