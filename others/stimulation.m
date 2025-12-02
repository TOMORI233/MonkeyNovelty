ccc;
fs = 500;
% y = [sin(2*pi*(0:1/fs:0.1)*20) + 2*sin(2*pi*(0:1/fs:0.1)*2), zeros(1, fix(0.4*fs))];
y = [sin(2*pi*(0:1/fs:0.1)*10), zeros(1, fix(0.4*fs))];

y = y .* [8; (1:1:7)'];
% y = y .* ones(7, 1);
y = y';
y = y(:)';
y = [zeros(1, fix(0.4*fs)), y];
y = y + rand(1, numel(y));
y = y ./ std(y);
% y = mFilter(y, fs, "fhp", 4);
tTemp = (0:length(y) - 1) / fs;

figure;
mSubplot(4,1,1);
plot(tTemp, y);

[res, f] = cwtAny(y, fs, "tPad", 10, 'outType', 'power');
res = squeeze(res);

mSubplot(4,1,2,[1,2],"alignment","center-top");
imagesc("XData", tTemp, "YData", f, "CData", res);
colormap('jet');
yscale('log');
yticks(2.^(0:nextpow2(max(f))));
set(gca, "XLimitMethod", "tight");
set(gca, "YLimitMethod", "tight");
scaleAxes(gca, "c", "uiOpt", "show");

mSubplot(4,1,4);
plot(tTemp, res(dsearchn(f,2), :));

[rho, p] = corr(tTemp(:), res(66, :)', "type", "Spearman")