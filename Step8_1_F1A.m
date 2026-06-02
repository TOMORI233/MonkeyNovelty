%%% Figure 1A: 10-ms zoom-in spectrogram, log-frequency display
clear; clc; close all;

%% Parameters
f0 = 245;                          % base frequency, Hz
nHarm = 7;
harmonics = f0 * 2.^(0:nHarm-1);   % 245 to 15680 Hz
amp = 1/numel(harmonics);
dur_ms = 100;

t_ms = linspace(0, dur_ms, 700);

% Use log2 frequency coordinate:
% y = log2(f / f0), so H1-H7 are located at 0,1,...,6
y_axis = linspace(-0.25, 6.25, 700);

S = zeros(numel(y_axis), numel(t_ms));

%% Build schematic harmonic bands in log-frequency coordinate
for i = 0:nHarm-1
    bw = 0.045;  % visual bandwidth in octave units
    S = S + exp(-0.5 * ((y_axis(:) - i) / bw).^2) * amp;
end

% Soft temporal envelope for clean edges
env = sin(linspace(0, pi, numel(t_ms))).^0.6;
S = S .* env;

%% Plot
fig = figure;
ax = mu.subplot(1, 1, 1, [0.5, 0.6]);
imagesc(t_ms, y_axis, S);
set(ax, 'YDir', 'normal');
colormap(parula);
mu.colorbar("ShowLimOnly", true, "Format", "%.2g");

xlabel('Time (ms)', 'FontSize', 14);
ylabel('Frequency (Hz)', 'FontSize', 14);

ylim([-0.25 6.25]);
xticks(0:50:100);

yticks(0:nHarm-1);
yticklabels(compose('%d', round(harmonics)));

mu.setPlotMode(fig, "pdf");
mu.exportFigure2PDF(fig, "..\Docs\Figures\pdf\single\Figure 1A.pdf", 80, 40);
