ccc;

%% Path
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\Prediction\9\average\CC\7-10Freq Passive\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\Prediction\8\average\CC\7-10Freq Passive\grangerres.mat");

SINGLEPATHs = dir("..\MAT Data\granger result minus base\Prediction\9\average\XX\7-10Freq Passive\grangerres.mat");

SINGLEPATHs = arrayfun(@(x) fullfile(x.folder, x.name), SINGLEPATHs, "UniformOutput", false);

%% Params
run("private\plotConfig.m");

colors = {'r', [1, 0.5, 0], 'b', 'k'};

%% 
for sIndex = 1:length(SINGLEPATHs)
    disp(['Current: ', SINGLEPATHs{sIndex}]);

    load(SINGLEPATHs{sIndex});

    fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
    fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

    % fIdx_show = find(f <= 70, 1):find(f <= 0.5, 1) - 1;
    fIdx_show = find(f <= 70, 1):length(f) - 1;
    tIdx_show = t >= ISI * (3 - 1) & t <= ISI * 6;
    
    dirNames = fieldnames(getVarsFromWorkspace("^grangerspctrm_.*$"));

    dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
    dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
    dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
    dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

    AREAs = cellfun(@(x) x(strfind(x, '_topo') + 5:end), dirNames, "UniformOutput", false);
    
    tuning = cell(length(dirNames), 1);

    figure;
    for dIndex = 1:length(dirNames)
        grangerspctrm = eval(dirNames{dIndex});

        % average across channels
        temp = squeeze(mean(grangerspctrm, 1));

        tuning{dIndex} = cellfun(@(x) mean(temp(x, :), 1), fIdx, "UniformOutput", false);
        tuning{dIndex} = cat(1, tuning{dIndex}{:});

        ax(dIndex) = mSubplot(2, 2, dIndex, "shape", "square-min", "padding_bottom", 0.05, "padding_top", 0.03);
        imagesc(ax(dIndex), "XData", t(tIdx_show), "YData", f(fIdx_show), "CData", temp(fIdx_show, tIdx_show));
        colormap(ax(dIndex), 'jet');
        set(ax(dIndex), "XLimitMethod", "tight");
        set(ax(dIndex), "YLimitMethod", "tight");
        set(ax(dIndex), "YScale", "log");
        addLines2Axes(ax(dIndex), struct("Y", 1000 / ISI, "color", "w", "width", 2));
        yticks(ax(dIndex), [0, 2.^(-1:nextpow2(max(f(fIdx_show))) - 1)]);
        title(ax(dIndex), dirs{dIndex});

        sz = get(gca, "Position");
        axes("Position", [sz(1) + sz(3), sz(2), 0.08, sz(4)]);
        hold on;
        y1 = mean(temp(fIdx_show, tIdx_show), 2) + std(temp(fIdx_show, tIdx_show), [], 2);
        y2 = mean(temp(fIdx_show, tIdx_show), 2) - std(temp(fIdx_show, tIdx_show), [], 2);
        fill([f(fIdx_show)' fliplr(f(fIdx_show)')], [y1(:)' fliplr(y2(:)')], [0, 0, 0], 'edgealpha', '0', 'facealpha', '0.3');
        plot(f(fIdx_show), mean(temp(fIdx_show, tIdx_show), 2), "LineWidth", 2, "Color", "k");
        set(gca, "View", [90, 90]);
        set(gca, "XDir", "reverse");
        set(gca, "XScale", "log");
        set(gca, "XTick", []);
        set(gca, "XMinorTick", "off");

        % mSubplot(2, 2, dIndex, "shape", "square-min", "alignment", "center-left", "nSize", [1/2, 1/2], "padding_left", 0.01, "margin_left", 0);
        % plotTopo(squeeze(mean(grangerspctrm(:, fIdx{1}, :), [2, 3])), [8, 8], "contourOpt", "off");
        % mColorbar;
        % plotLayout(gca, 2 * (monkeyID - 1) + 2 - mod(dIndex, 2)');
    end

    cb = colorbar(ax(end), "Position", [0.95, sz(2), 0.01, 0.8]);
    cb.Label.String = '\DeltaGC';
    cb.Label.FontSize = 12;
    cb.Label.FontWeight = 'bold';
    cb.Label.Rotation = -90;
    cb.Label.VerticalAlignment = 'bottom';
    cRange = scaleAxes(ax, "c", "off", "ignoreInvisible", true);
    % mPrint(gcf, "..\Figures\granger final output\CC\Prediction granger average.jpg", "-djpeg", "-r600");

    figure;
    for fIndex = 1:length(fIdx)
        mSubplot(2, 3, fIndex, "shape", "square-min", "margin_bottom", 0.15);
        hold on;
        for dIndex = 1:length(tuning)
            plot(t(tIdx_show), tuning{dIndex}(fIndex, tIdx_show), "Color", colors{dIndex}, "LineWidth", 2, "DisplayName", dirs{dIndex});
        end
        title(fBands{fIndex});
        if fIndex == 1
            legend;
        end
    end
    scaleAxes("y");
end

%% 
[~, ~, MONKEY] = getLastDirPath(SINGLEPATHs{1}, 2);
setAxes(ax(:), "Visible", "off");
for dIndex = 1:length(dirs)
    mExportgraphics(ax(dIndex), ...
        ['..\Figures\granger final output\', MONKEY, '\Prediction\granger\Prediction TFR ', dirNames{dIndex}, ' passive.jpg'], ...
        "Resolution", 600);
end
exportcolorbar(cRange, ['..\Figures\granger final output\', MONKEY, '\Prediction\granger\Prediction TFR colorbar passive.jpg'], 'jet');

%% 
[t(:), tuning{1}'];
[t(:), tuning{3}'];
