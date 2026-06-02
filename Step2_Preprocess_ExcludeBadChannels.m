ccc;
temp = dir("D:\Lab members\XHX\ECOG\MAT Data\pre (granger)\single\**\7-10Freq Active\**\ICA res_*.mat");

idx1 = contains({temp.name}', 'AC');
idx2 = contains({temp.folder}', '\CC\');

paths = arrayfun(@(x) fullfile(x.folder, x.name), temp, "UniformOutput", false);

badChsCC_AC_all = cellfun(@load, paths(idx1 & idx2));
badChsCC_AC = unique(cat(2, badChsCC_AC_all.badChs));

badChsCC_PFC_all = cellfun(@load, paths(~idx1 & idx2));
badChsCC_PFC = unique(cat(2, badChsCC_PFC_all.badChs));

badChsXX_AC_all = cellfun(@load, paths(idx1 & ~idx2));
badChsXX_AC = unique(cat(2, badChsXX_AC_all.badChs));

badChsXX_PFC_all = cellfun(@load, paths(~idx1 & ~idx2));
badChsXX_PFC = unique(cat(2, badChsXX_PFC_all.badChs));

varNames = fieldnames(mu.getVarsFromWorkspace("^badChs.*$"));
save("private\badChs.mat", varNames{:});
