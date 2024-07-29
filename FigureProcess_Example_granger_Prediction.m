ccc;

%% Path
SINGLEPATHs = dir("..\MAT Data\granger result minus base\Prediction\7\population\CC\7-10Freq Active\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\Prediction\7\population\XX\7-10Freq Active\grangerres.mat");
SINGLEPATHs = arrayfun(@(x) fullfile(x.folder, x.name), SINGLEPATHs, "UniformOutput", false);

%% Params
run("private\plotConfig.m");

exampleChAC = 5;
exampleChPFC = 8;

%% 
for sIndex = 1:length(SINGLEPATHs)
    disp(['Current: ', SINGLEPATHs{sIndex}]);

    load(SINGLEPATHs{sIndex});
    
    dirNames = fieldnames(getVarsFromWorkspace("^grangerspctrm_.*$"));

    dirs = cellfun(@(x) strrep(x, 'grangerspctrm_', ''), dirNames, "UniformOutput", false);
    dirs = cellfun(@(x) strrep(x, '2', '→'), dirs, "UniformOutput", false);
    dirs = cellfun(@(x) strrep(x, '_', ' | '), dirs, "UniformOutput", false);
    dirs = cellfun(@(x) strrep(x, 'topo', ''), dirs, "UniformOutput", false);

    AREAs = cellfun(@(x) x(strfind(x, '_topo') + 5:end), dirNames, "UniformOutput", false);
    
    clearvars Figs
    for dIndex = 1:length(dirNames)
        temp = eval(dirNames{dIndex});
        exampleCh = eval(['exampleCh', AREAs{dIndex}]);

        Figs(dIndex) = figure;
        mSubplot(1, 1, 1, "shape", "square-min");
        imagesc("XData", t, "YData", f, "CData", squeeze(temp(exampleCh, :, :)));
        set(gca, "XLimitMethod", "tight");
        set(gca, "YLimitMethod", "tight");
        set(gca, "YScale", "log");
        yticks([0, 2.^(0:nextpow2(max(f)) - 1)]);
        title([dirs{dIndex}, '-', num2str(exampleCh)]);
        colormap('jet');
        cb = colorbar("Position", [0.75, 0.12, 0.01, 0.8]);
        cb.Label.String = '\DeltaGC';
        cb.Label.FontSize = 12;
        cb.Label.FontWeight = 'bold';
        cb.Label.Rotation = -90;
        cb.Label.VerticalAlignment = 'bottom';
    end

    scaleAxes(Figs, "c", "on", "symOpt", "positive");

    dirs = strrep(dirs, '|', 'topo');
    dirs = strrep(dirs, '→', '2');
    for dIndex = 1:length(dirNames)
        exampleCh = eval(['exampleCh', AREAs{dIndex}]);
        print(Figs(dIndex), ['..\Figures\granger final output\Prediction-7 GC TFR example_', dirs{dIndex}, '-', num2str(exampleCh), '.jpg'], "-djpeg", "-r600");
    end
    
end