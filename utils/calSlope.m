function slope = calSlope(trialsECOG, fs, t, foi, windowSlope)
% fs in Hz
% window, windowSlope in ms
% slope: [nch x 1] in s^-1

T = 10e3; % ms, total pad duration
segNum = 20;

chMean = mu.calchMean(trialsECOG, "tail"); % [nch x ntime]
[cwtres, f] = mu.cwt(chMean, fs, segNum, "tPad", T / 1e3, "mode", "GPU", "outType", "amp");
pw = squeeze(cwtres).^2; % [nch x nfreq x ntime]

fIdx = dsearchn(f, foi(:));
fIdx = fIdx(2):fIdx(1);
pw = squeeze(mean(pw(:, fIdx, :), 2)); % [nch x ntime]
tIdx = t >= windowSlope(1) & t <= windowSlope(2);

p_fit = mu.rowfun(@(x) polyfit(t(tIdx) * 1e-3, x(tIdx), 1), pw, "UniformOutput", false);
slope = cellfun(@(x) x(1), p_fit);

return;
end