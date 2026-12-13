function showQCBlockMatrix(base)

    [rows,cols] = size(base);

    % White background
    imagesc(ones(rows,cols));

    colormap(gca,gray(2));
    clim([0 1]);

    axis equal tight;

    title('QC-LDPC Circulant Block Representation');

    xlabel('Block Column');
    ylabel('Block Row');

    xticks(1:cols);
    yticks(1:rows);

    hold on;

    % Draw block boundaries and labels
    for i = 1:rows

        for j = 1:cols

            shift = base(i,j);

            rectangle('Position',[j-0.5,i-0.5,1,1], ...
                'EdgeColor','black','LineWidth',1);

            text(j,i,sprintf('I_{%d}',shift), ...
                'Interpreter','tex', ...
                'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', ...
                'FontSize',12, ...
                'FontWeight','bold', ...
                'Color','black');

        end

    end

    hold off;

end