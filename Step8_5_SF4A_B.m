ccc;

%% Path
% 700
% SINGLEPATHs = dir("..\MAT Data\granger result minus base (ext)\Prediction\9\single\CC\7-10Freq Active\cc20220908\grangerres.mat");

% 400
SINGLEPATHs = dir("..\MAT Data\granger result minus base (ext)\Prediction\9\single\CC\7-10Freq Active\cc20221019\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base (ext)\Prediction\9\single\XX\7-10Freq Active\xx20221017\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base (ext)\Prediction\9\single\XX\7-10Freq Active\xx20221018\grangerres.mat");

SINGLEPATHs = arrayfun(@(x) fullfile(x.folder, x.name), SINGLEPATHs, "UniformOutput", false);

%% Params
run("private\plotConfig.m");

colorsDir = {[0.53 0.16 0.55], [0.3 0.72 0.28]}; % AC->PFC, PFC->AC
colors = {[1 0 0], [0.67 0.38 0.65], [0.96 0.5 0.2], [0.4 0.8 0.85], [0.44 0.75 0.27], [0.36 0.33 0.64]};

%% 
for sIndex = 1:length(SINGLEPATHs)
    disp(['Current: ', SINGLEPATHs{sIndex}]);

    load(SINGLEPATHs{sIndex});

    fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
    fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);

    fIdx_show = find(f <= 70, 1):numel(f) - 1;
    tIdx_show = t >= ISI * (3 - 1) & t <= ISI * 6;
    
    dirNames = fieldnames(mu.getVarsFromWorkspace("^grangerspctrm_.*$"));
    dirNames = dirNames([1, 3]); % reserve 2 directions

    dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
    dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
    dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
    dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

    tuning = cell(length(dirNames), 1);

    figure;
    for dIndex = 1:numel(dirs)
        grangerspctrm = eval(dirNames{dIndex});

        % average across channels
        temp = squeeze(mean(grangerspctrm, 1));

        tuning{dIndex} = cellfun(@(x) mean(temp(x, :), 1), fIdx, "UniformOutput", false);
        tuning{dIndex} = cat(1, tuning{dIndex}{:});

        ax1(dIndex) = mu.subplot(1, 2, dIndex, [0.8, 0.8]);
        imagesc("XData", t(tIdx_show), "YData", f(fIdx_show), "CData", temp(fIdx_show, tIdx_show));
        set(gca, "XLimitMethod", "tight");
        set(gca, "YLimitMethod", "tight");
        set(gca, "YScale", "log");
        yticks([0, 2.^(-1:2:nextpow2(max(f(fIdx_show))) - 1)]);
        if dIndex > 1
            yticklabels('');
        end
        xticks(min(t(tIdx_show)):ISI:max(t(tIdx_show)));
        temp = compose('%2g', (min(t(tIdx_show)):ISI:max(t(tIdx_show))) / 1e3);
        temp(2:2:end) = {''};
        xticklabels(temp);
        set(gca, "YMinorTick", "off");
    end

    colormap('jet');
    mu.colorbar(ax1(end));
    cRange = mu.scaleAxes(ax1, "c", "off", "ignoreInvisible", true);

    sz = get(ax1(1), "Position");
    ax2 = axes("Position", [(sz(1) + sz(3) + ax1(2).Position(1)) / 2 - 0.04, sz(2), 0.08, sz(4)]);
    for dIndex = 1:numel(dirs)
        grangerspctrm = eval(dirNames{dIndex});
        temp = squeeze(mean(grangerspctrm, 1));
        plot(ax2, f(fIdx_show), mean(temp(fIdx_show, tIdx_show), 2), "LineWidth", 0.75, "Color", colorsDir{dIndex});
        mu.addWaveError(ax2, f(fIdx_show), mean(temp(fIdx_show, tIdx_show), 2), std(temp(fIdx_show, tIdx_show), [], 2), "Color", colorsDir{dIndex});
    end
    ylim([2, 6] * 1e-3);
    yticks((2:2:6) * 1e-3);
    set(ax2, "View", [90, 90]);
    set(ax2, "XDir", "reverse");
    set(ax2, "XScale", "log");
    set(ax2, "XTick", []);
    set(ax2, "XMinorTick", "off");
    set(ax2, "YAxisLocation", "right");
    ax2.XAxis.Visible = "off";
    mu.setAxes(gcf, "default");
    mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 4A.pdf', 140, 60);

    figure;
    for dIndex = 1:numel(dirs)
        mu.subplot(1, 2, dIndex, [0.8, 0.8]);
        hold on;
        for fIndex = 1:numel(fIdx)
            plot(t(tIdx_show), tuning{dIndex}(fIndex, tIdx_show), "Color", colors{fIndex}, "LineWidth", 0.75);
        end
        xticks(min(t(tIdx_show)):ISI:max(t(tIdx_show)));
        temp = compose('%2g', (min(t(tIdx_show)):ISI:max(t(tIdx_show))) / 1e3);
        temp(2:2:end) = {''};
        xticklabels(temp);
    end
    yRange = mu.scaleAxes("y", [2.5, 6] * 1e-3);
    mu.addLines(struct("X", [4, 6] * ISI, ...
                       "Y", ones(1, 2) * yRange(1) + diff(yRange) * 0.01, ...
                       "color", [0.99 0.73 0.2], ...
                       "width", 2, "style", "-"));
    mu.setAxes(gcf, "default");
    mu.exportFigure2PDF(gcf, '..\Docs\Figures\pdf\single\SFigure 4B.pdf', 140, 50);
end
