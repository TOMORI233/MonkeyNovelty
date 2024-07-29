ccc;

GRANGERPATHs = dir("..\MAT Data\granger result raw\PE\**\population\**\*.mat");
GRANGERPATHs = arrayfun(@(x) fullfile(x.folder, x.name), GRANGERPATHs, "UniformOutput", false);
GRANGERPATHs(contains(GRANGERPATHs, '\PE\1\')) = [];

data = cellfun(@(x) load(x).res, GRANGERPATHs);
f = data(1).freq;
t = data(1).time;
grangerspctrm = cat(1, data.grangerspctrm);

step = 50;
binSize = 100;
edges = (min(t) + binSize / 2:step:max(t) - binSize / 2)';
tRanges = mat2cell([edges - binSize / 2, edges + binSize / 2], ones(length(edges), 1));
tIdx = cellfun(@(x) find(t >= x(1), 1):find(t >= x(2), 1), tRanges, "UniformOutput", false);
temp = cellfun(@(x) mean(grangerspctrm(:, :, x), 3), tIdx, "UniformOutput", false);
grangerspctrm = cat(3, temp{:});

nFreq = size(grangerspctrm, 2);
grangerspctrm = reshape(permute(grangerspctrm, [1, 3, 2]), [], nFreq);

%%
[rho, p] = corr(grangerspctrm, "type", "Spearman");

%%
D = squareform(1 - rho);

% Statistical significant level d_th
alphaVal = 0.01;
temp = tinv(1 - alphaVal, nFreq - 2) ^ 2 / (nFreq - 2);
d_th = 1 - sqrt(temp / (1 + temp));

% Visualization
Z = linkage(D, "complete"); % "complete" | "average" | "single"
T = cluster(Z, "cutoff", d_th, "Criterion", "distance");
figure;
dendrogram(Z, 0, "ColorThreshold", d_th, "Labels", num2str(roundn(f, -2)), "Orientation", "left");
set(gca, "FontSize", 8, "FontWeight", "normal");

clusters = unique(T);
fRanges = cell(length(clusters), 1);
for index = 1:length(clusters)
    fRanges{index} = f(T == clusters(index));
end

[~, idx] = sort(cellfun(@(x) x(end), fRanges));
fRanges = fRanges(idx);
