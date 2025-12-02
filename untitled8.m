ccc;

dataGC = load("Prediction corr.mat");
data(1) = load("Prediction CC.mat");
data(2) = load("Prediction XX.mat");

MONKEYs = {'CC', 'XX'};

%% 
dirs = dataGC.dirs;
ord = dataGC.ord;

p = zeros(4, length(data));
for mIndex = 1:length(data)
    figure("WindowState", "maximized");
    for dIndex = 1:length(dirs)
        ax1(dIndex) = mSubplot(2, 4, dIndex, "shape", "square-min");
        ax2(dIndex) = mSubplot(2, 4, dIndex + 4, "shape", "square-min");

        temp1 = squeeze(mean(dataGC.rho{dIndex}(:, 1, :, mIndex), 3));
        plotTopo(ax1(dIndex), temp1, [8, 8], "contourOpt", "off");
        title(ax1(dIndex), dirs{dIndex});

        temp2 = abs(cellfun(@(x) x(1), data(mIndex).p_fit_AC{1}) );
        temp3 = abs(cellfun(@(x) x(1), data(mIndex).p_fit_PFC{1}));
        [~, pAC] = corr(temp1, temp2, "type", "Spearman", "tail", "right");
        [~, pPFC] = corr(temp1, temp3, "type", "Spearman", "tail", "right");
        if mod(dIndex, 2) == 1
            p(dIndex, mIndex) = pAC;
            plotTopo(ax2(dIndex), temp2, [8, 8], "contourOpt", "off");
            plotLayout(ax2(dIndex), 2 * mIndex - 1);
            plotLayout(ax1(dIndex), 2 * mIndex - 1);
        else
            p(dIndex, mIndex) = pPFC;
            plotTopo(ax2(dIndex), temp3, [8, 8], "contourOpt", "off");
            plotLayout(ax2(dIndex), 2 * mIndex);
            plotLayout(ax1(dIndex), 2 * mIndex);
        end
        if dIndex == 1
            ylabel(ax1(dIndex), '2-Hz GC slope');
            ylabel(ax2(dIndex), '2-Hz spectrum slope');
        end
        
        addTitle2Fig(MONKEYs{mIndex});
        scaleAxes(ax1, "c");
        scaleAxes(ax2, "c", "on");
    end
end
