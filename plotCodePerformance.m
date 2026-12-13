
function plotCodePerformance(stats)

% Plot BER, BLER and FER for one code family.

    metricNames = {'BER','BLER','FER'};

    metricTitles = { ...
        'Bit Error Rate', ...
        'Block Error Rate', ...
        'Frame Error Rate'};

    figure('Name',[stats.name ' Performance'], ...
        'Color','w', ...
        'Position',[100 100 1250 420]);

    tiledlayout(1,3,'TileSpacing','compact');

    for i = 1:3

        nexttile;

        values = stats.(metricNames{i});

        valid = values>0;

        if any(valid)

            semilogy(stats.EbN0dB(valid),values(valid), ...
                '-o', ...
                'LineWidth',1.5, ...
                'MarkerSize',6);

        else

            text(0.5,0.5,'No errors observed', ...
                'Units','normalized', ...
                'HorizontalAlignment','center');

        end

        xlabel('E_b/N_0 (dB)');

        ylabel(metricNames{i});

        title(metricTitles{i});

        grid on;
        grid minor;

    end

    sgtitle(sprintf('%s | n = %d, k = %d, R = %.4f', ...
        stats.name,stats.n,stats.k,stats.rate));

end
