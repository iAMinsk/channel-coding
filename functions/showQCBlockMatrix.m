function showQCBlockMatrix(base)

% SHOWQCBLOCKMATRIX Display the QC protograph.
%
% A value of -1 represents a zero block.
% Other values represent circulant permutation matrices.

    [rows,cols] = size(base);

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

    for i = 1:rows

        for j = 1:cols

            rectangle('Position',[j-0.5,i-0.5,1,1], ...
                'EdgeColor','black','LineWidth',1);

            if base(i,j) == -1

                label = '0';

            else

                label = sprintf('P_{%d}',base(i,j));

            end

            text(j,i,label, ...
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
