% Batch daily result and make comparison
ccc;

%% Path
GRANGERPATHs0 = dir(fullfile('..\MAT Data\granger result minus base\**\single\**\grangerres.mat'));
GRANGERPATHs0 = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs0, "UniformOutput", false);

[~, temp] = cellfun(@(x) mu.getlastpath(x, 6), GRANGERPATHs0, "UniformOutput", false);
MONKEYs = unique(cellfun(@(x) x{4}, temp, "UniformOutput", false));
Protocols = unique(cellfun(@(x) x{5}, temp, "UniformOutput", false));
TYPEs = unique(cellfun(@(x) fullfile(x{1}, x{2}), temp, "UniformOutput", false));

%% Params
run("private\plotConfig.m");

%% Plot
% Roop for each monkey
for mIndex = 1:length(MONKEYs)

    % Roop for PE dev, PE std, Prediction
    for typeIndex = 1:length(TYPEs)

        % Roop for each protocol
        for pIndex = 1:length(Protocols)
            disp(['Current: ', MONKEYs{mIndex}, ' | ', TYPEs{typeIndex}, ' | ', Protocols{pIndex}]);

            idx = contains(GRANGERPATHs0, TYPEs{typeIndex}) & ...
                  contains(GRANGERPATHs0, Protocols{pIndex}) & ...
                  contains(GRANGERPATHs0, MONKEYs{mIndex});

            if ~any(idx)
                continue;
            end
            
            GRANGERPATHs = GRANGERPATHs0(idx);

            FIGUREPATH = fullfile('..\Figures\granger daily comparison\', TYPEs{typeIndex}, MONKEYs{mIndex}, Protocols{pIndex});
            mkdir(FIGUREPATH);

            data = cellfun(@load, GRANGERPATHs);
            varNames0 = fieldnames(data);
            idx = cellfun(@isempty, regexp(varNames0, "^grangerspctrm_(?!target|source).*$"));
            varNames = varNames0(~idx);
            for vIndex = 1:length(varNames)
                temp = cat(4, data.(varNames{vIndex}));
                temp = permute(temp, [4, 1, 2, 3]);
                assignin("caller", varNames{vIndex}, temp);
            end
            mu.parsestruct(data(1), varNames0{idx});
            
            % Tuning
            nDay = length(data);
            fIdx = cellfun(@(x) unique(dsearchn(f, x')), fRanges, "UniformOutput", false);
            fIdx = cellfun(@(x) x(1):x(end), fIdx, "UniformOutput", false);
            tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);
            section_granger_tuning_population;

            % Plot
            section_granger_subplot_population;
        end

    end


end
