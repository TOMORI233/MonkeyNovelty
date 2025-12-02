ccc;

% CC
MATPATHs = dir("..\MAT Data\pre (re-referenced)\single\CC\7-10Freq Active\*\Prediction Data_*.mat");
exampleChAC = 15;
exampleChPFC = 24;
posIndex = [1, 2];
MONKEY = 'CC';

AREAs = unique(arrayfun(@(x) x.name(strfind(x.name, '_') + 1:strfind(x.name, '.mat') - 1), MATPATHs, "UniformOutput", false));
MATPATHs = arrayfun(@(x) fullfile(x.folder, x.name), MATPATHs, "UniformOutput", false);

%% 
load(MATPATHs{1});

%% 
window = [0, 3500];
temp = mu.cutdata(trialsECOG, windowP, window);
temp = cat(3, temp{:});
[A1, f1, ~, psd1] = mu.fft(temp, fs, [], 2);
psd1 = squeeze(mean(psd1, [1, 3]));
A1 = squeeze(mean(A1, [1, 3]));

windowBase = [-500, 0];
temp = mu.cutdata(trialsECOG, windowP, windowBase);
temp = cat(3, temp{:}); 
[A2, f2, ~, psd2] = mu.fft(temp, fs, [], 2);
psd2 = squeeze(mean(psd2, [1, 3]));
A2 = squeeze(mean(A2, [1, 3]));

%%
figure;
mu.subplot(1, 2, 1, "shape", "square-min");
plot(f1, psd1, "Color", [255, 100, 100]/255, "DisplayName", "Stimuli");
hold on;
plot(f2, psd2, "Color", [0, 100, 255]/255, "DisplayName", "Baseline");
legend;
xlabel("Frequency (Hz)");
ylabel("Power spectral density (\muV^2/Hz)");
xlim([0, 70]);

mu.subplot(1, 2, 2, "shape", "square-min");
plot(f1, A1, "Color", [255, 100, 100]/255, "DisplayName", "Stimuli");
hold on;
plot(f2, A2, "Color", [0, 100, 255]/255, "DisplayName", "Baseline");
legend;
xlabel("Frequency (Hz)");
ylabel("Amplitude (\muV)");
xlim([0, 70]);

