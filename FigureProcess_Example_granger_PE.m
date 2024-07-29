clear; clc;

%% Path
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\PE\1\population\CC\*Active\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\PE\1.02\population\CC\*Active\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\PE\1.04\population\CC\*Active\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\PE\1.06\population\CC\*Active\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result minus base\PE\1.08\population\CC\*Active\grangerres.mat");
SINGLEPATHs = dir("..\MAT Data\granger result minus base\PE\dev\population\CC\*Active\grangerres.mat");

% SINGLEPATHs = dir("..\MAT Data\granger result diff\PE\1.02\population\CC\*Active\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result diff\PE\1.04\population\CC\*Active\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result diff\PE\1.06\population\CC\*Active\grangerres.mat");
% SINGLEPATHs = dir("..\MAT Data\granger result diff\PE\1.08\population\CC\*Active\grangerres.mat");

SINGLEPATHs = arrayfun(@(x) fullfile(x.folder, x.name), SINGLEPATHs, "UniformOutput", false);

%% Params
run("private\plotConfig.m");

exampleChAC = 7;
exampleChPFC = 53;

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
    
    clearvars Figs mAxes
    for dIndex = 1:length(dirNames)
        temp = eval(dirNames{dIndex});
        exampleCh = eval(['exampleCh', AREAs{dIndex}]);
        temp = squeeze(temp(exampleCh, :, :));

        Figs(dIndex) = figure;
        mAxes1(dIndex) = mSubplot(1, 1, 1, "shape", "square-min");
        imagesc("XData", t, "YData", f, "CData", temp);
        set(gca, "XLimitMethod", "tight");
        set(gca, "YScale", "log");
        yticks([0, 2.^(-1:nextpow2(max(f)) - 1)]);
        title([dirs{dIndex}, '-', num2str(exampleCh)]);
        colormap('jet');
        sz = get(gca, "Position");
        cb = colorbar("Position", [0.85, sz(2), 0.01, sz(4)]);
        cb.Label.String = '\DeltaGC';
        cb.Label.FontSize = 12;
        cb.Label.FontWeight = 'bold';
        cb.Label.Rotation = -90;
        cb.Label.VerticalAlignment = 'bottom';

        mAxes2(dIndex) = axes(Figs(dIndex), "Position", [sz(1) + sz(3), sz(2), 0.08, sz(4)]);
        plot(f, mean(temp, 2), "LineWidth", 2, "Color", "k");
        hold on;
        y1 = mean(temp, 2) + std(temp, [], 2);
        y2 = mean(temp, 2) - std(temp, [], 2);
        fill([f(:)' fliplr(f(:)')], [y1(:)' fliplr(y2(:)')], [0, 0, 0], 'edgealpha', '0', 'facealpha', '0.3');
        set(gca, "View", [90, 90]);
        set(gca, "XDir", "reverse");
        set(gca, "XScale", "log");
        set(gca, "XTick", []);
        set(gca, "XMinorTick", "off");
    end
    
    scaleAxes(mAxes1, "x", [0, 600]);
    scaleAxes(mAxes1, "y", [min(cat(2, fRanges{:})), max(cat(2, fRanges{:}))]);
    scaleAxes(mAxes1, "c", "on", "symOpt", "positive");
    scaleAxes(mAxes2, "x", [min(cat(2, fRanges{:})), max(cat(2, fRanges{:}))]);

    dirs = strrep(dirs, '|', 'topo');
    dirs = strrep(dirs, '→', '2');
    for dIndex = 1:length(dirNames)
        exampleCh = eval(['exampleCh', AREAs{dIndex}]);
        print(Figs(dIndex), ['..\Figures\granger final output\CC\PE diff-1.06 GC TFR example_', dirs{dIndex}, '-', num2str(exampleCh), '.jpg'], "-djpeg", "-r600");
    end
    
end