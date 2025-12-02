ccc;

data1 = load("Prediction corr.mat");
data2 = load("Prediction corr ext CC.mat");

%% 
rhoA = cellfun(@(x) x(:, :, :, 1), data1.rho, "UniformOutput", false);
rhoP = data2.rho;

rhoA = cat(4, rhoA{:}); % chan_freq_nstd_dir
rhoP = cat(4, rhoP{:});

rhoA = squeeze(mean(rhoA, 3)); % chan_freq_dir
rhoP = squeeze(mean(rhoP, 3));

%% 
p = zeros(size(rhoA, [2, 3]));
for dIndex = 1:size(p, 2)
    for fIndex = 1:size(p, 1)
        [~, p(fIndex, dIndex)] = corr(rhoA(:, fIndex, dIndex), rhoP(:, fIndex, dIndex), "type", "Spearman", "tail", "right");
    end
end