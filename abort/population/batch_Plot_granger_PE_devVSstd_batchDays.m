% Batch daily result and make comparison
ccc;

%% Path
GRANGERPATHsDEV0 = dir(fullfile('..\MAT Data\granger result minus base\PE\dev\single\**\grangerres.mat'));
GRANGERPATHsDEV0 = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHsDEV0, "UniformOutput", false);

GRANGERPATHsSTD0 = dir(fullfile('..\MAT Data\granger result minus base\PE\1\single\**\grangerres.mat'));
GRANGERPATHsSTD0 = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHsSTD0, "UniformOutput", false);

[~, temp] = cellfun(@(x) mu.getlastpath(x, 3), GRANGERPATHsDEV0, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{1}, temp, "UniformOutput", false));
Protocols = unique(cellfun(@(x) x{2}, temp, "UniformOutput", false));

%% Params
run("private\plotConfig.m");

%% Plot
% Roop for each monkey
for mIndex = 1:length(MONKEYs)

    % Roop for each protocol
    for pIndex = 1:length(Protocols)
        disp(['Current: ', MONKEYs{mIndex}, ' | ', Protocols{pIndex}]);

        MATPATH = getAbsPath(fullfile('..\MAT Data\granger result daily comparison\PE\', MONKEYs{mIndex}, Protocols{pIndex}));
        FIGUREPATH = fullfile('..\Figures\granger daily comparison\PE\diff\', MONKEYs{mIndex}, Protocols{pIndex});
        mkdir(FIGUREPATH);

        try
            load(fullfile(MATPATH, 'grangerres.mat'));
        catch
            idx = contains(GRANGERPATHsDEV0, Protocols{pIndex}) & ...
                  contains(GRANGERPATHsDEV0, MONKEYs{mIndex});
            GRANGERPATHsDEV = GRANGERPATHsDEV0(idx);
            GRANGERPATHsSTD = GRANGERPATHsSTD0(idx);

            dataDEV = cellfun(@load, GRANGERPATHsDEV);
            dataSTD = cellfun(@load, GRANGERPATHsSTD);
            varNames0 = fieldnames(dataDEV);
            idx = cellfun(@isempty, regexp(varNames0, "^grangerspctrm_(?!target|source).*$"));
            varNames = varNames0(~idx);
            for vIndex = 1:length(varNames)
                temp1 = cat(4, dataDEV.(varNames{vIndex}));
                temp1 = permute(temp1, [4, 1, 2, 3]);

                temp2 = cat(4, dataSTD.(varNames{vIndex}));
                temp2 = permute(temp2, [4, 1, 2, 3]);

                assignin("caller", varNames{vIndex}, temp1 - temp2);
            end
            mu.parsestruct(dataDEV(1), varNames0{idx});
            clearvars dataDEV dataSTD

            % Tuning
            nDay = length(GRANGERPATHsDEV);
            fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
            fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);
            tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);
            section_granger_tuning_population;

            % Save
            varNames0 = [varNames0; {'nDay'}; {'fIdx'}; {'tIdx'}; fieldnames(mu.getVarsFromWorkspace("^GC_tuning_.*$"))];
            save(fullfile(MATPATH, 'grangerres.mat'), varNames0{:}, '-v7.3');
        end

        % Plot
        section_granger_subplot_population;
    end

end
