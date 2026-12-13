function plotBinaryMatrix(M,matrixTitle,splitColumn)

    if nargin < 3
        splitColumn = [];
    end

    [rows,cols] = size(M);

    hold on;

    % Draw white cells with black boundaries and binary values
    for i = 1:rows

        for j = 1:cols

            rectangle('Position',[j-0.5,i-0.5,1,1], ...
                'FaceColor','w', ...
                'EdgeColor','k', ...
                'LineWidth',0.8);

            text(j,i,num2str(M(i,j)), ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'Color','black', ...
                'FontSize',10);

        end

    end

    % Separate systematic and parity sections when requested
    if ~isempty(splitColumn)

        plot([splitColumn+0.5 splitColumn+0.5], ...
             [0.5 rows+0.5],'k-', ...
             'LineWidth',2);

    end

    xlim([0.5 cols+0.5]);
    ylim([0.5 rows+0.5]);

    set(gca,'YDir','reverse', ...
        'XTick',1:cols, ...
        'YTick',1:rows, ...
        'Color','w', ...
        'Box','on', ...
        'TickLength',[0 0]);

    axis equal;

    title(matrixTitle);
    xlabel('Columns');
    ylabel('Rows');

    hold off;

end