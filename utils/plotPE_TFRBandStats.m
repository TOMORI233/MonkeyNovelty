function res = plotPE_TFRBandStats(cwtres, f, t, opts)
%PLOTPE_TFRBANDSTATS Plot band-specific deviant-minus-standard TFR statistics.
%
% Usage:
%   res = plotPE_TFRBandStats(cwtres, f, t);
%
% Inputs:
%   cwtres : 5 x 1 cell, each cell is nCh x nFreq x nTime CWT magnitude
%   f      : nFreq x 1 or 1 x nFreq frequency vector, in Hz
%   t      : nTime x 1 or 1 x nTime time vector, usually in ms
%
% Name-value options:
%   opts.timeWin      : time window for statistics, default [0 350]
%   opts.ratioLabels  : labels for conditions, default ["1","1.02","1.04","1.06","1.08"]
%   opts.bandNames    : frequency band names
%   opts.bandEdges    : nBand x 2 frequency ranges
%   opts.chIdx        : selected channels, default all channels
%   opts.test         : "ttest" or "signrank", default "ttest"
%   opts.doFDR        : logical, default true
%   opts.climMode     : "symmetric" or "auto", default "symmetric"
%   opts.titleText    : title string, default ""
%   opts.showText     : show numerical values, default true
%   opts.showStars    : show significance stars, default true
%
% Output:
%   res.deltaBand     : nBand x nDev, mean deviant-minus-standard magnitude
%   res.p             : nBand x nDev raw p-values
%   res.pFDR          : nBand x nDev FDR-corrected p-values
%   res.deltaCh       : nCh x nBand x nDev channel-wise values
%   res.bandNames
%   res.devLabels

arguments
    cwtres cell
    f double
    t double

    opts.timeWin (1,2) double = [0 350]
    opts.ratioLabels string = ["1", "1.02", "1.04", "1.06", "1.08"]

    opts.bandNames string = ["δ", "θ", "α", "β", "γ"]
    opts.bandEdges double = [0.6 4; 4 8; 8 14; 14 30; 30 70]

    opts.chIdx double = []
    opts.test string {mustBeMember(opts.test, ["ttest", "signrank"])} = "ttest"
    opts.doFDR (1,1) logical = true

    opts.climMode string {mustBeMember(opts.climMode, ["symmetric", "auto"])} = "symmetric"
    opts.titleText string = ""
    opts.showText (1,1) logical = true
    opts.showStars (1,1) logical = true
end

%% Basic checks
nCond = numel(cwtres);
if nCond < 2
    error("cwtres must contain at least one standard condition and one deviant condition.");
end

f = f(:);
t = t(:);

[nCh, nFreq, nTime] = size(cwtres{1});

if isempty(opts.chIdx)
    opts.chIdx = 1:nCh;
end

for i = 1:nCond
    sz = size(cwtres{i});
    if numel(sz) ~= 3 || sz(1) ~= nCh || sz(2) ~= nFreq || sz(3) ~= nTime
        error("All cells in cwtres must have the same size: nCh x nFreq x nTime.");
    end
end

if numel(f) ~= nFreq
    error("Length of f does not match nFreq.");
end

if numel(t) ~= nTime
    error("Length of t does not match nTime.");
end

if numel(opts.ratioLabels) ~= nCond
    error("opts.ratioLabels must have the same length as cwtres.");
end

%% Settings
devIdx = 2:nCond;
devLabels = opts.ratioLabels(devIdx);

nDev  = numel(devIdx);
nBand = size(opts.bandEdges, 1);

tMask = t >= opts.timeWin(1) & t <= opts.timeWin(2);
if ~any(tMask)
    error("No time points found in opts.timeWin.");
end

%% Compute channel-wise deviant-minus-standard band magnitude
stdData = cwtres{1}(opts.chIdx, :, :);

deltaCh = nan(numel(opts.chIdx), nBand, nDev);
deltaBand = nan(nBand, nDev);
p = nan(nBand, nDev);

for iDev = 1:nDev
    devData = cwtres{devIdx(iDev)}(opts.chIdx, :, :);
    diffData = devData - stdData; % nCh x nFreq x nTime

    for iBand = 1:nBand
        fMask = f >= opts.bandEdges(iBand, 1) & f < opts.bandEdges(iBand, 2);

        if ~any(fMask)
            warning("No frequency points found for band %s.", opts.bandNames(iBand));
            continue;
        end

        temp = diffData(:, fMask, tMask);
        temp = squeeze(mean(temp, [2 3], "omitnan")); % nCh x 1

        deltaCh(:, iBand, iDev) = temp;
        deltaBand(iBand, iDev) = mean(temp, "omitnan");

        switch opts.test
            case "ttest"
                [~, p(iBand, iDev)] = ttest(temp, 0, "Tail", "right");
            case "signrank"
                p(iBand, iDev) = signrank(temp, 0, "Tail", "right");
        end
    end
end

%% FDR correction
if opts.doFDR
    pVec = p(:);
    valid = ~isnan(pVec);

    pFDRVec = nan(size(pVec));

    if exist("mafdr", "file")
        pFDRVec(valid) = mafdr(pVec(valid), "BHFDR", true);
    else
        pFDRVec(valid) = local_bh_fdr(pVec(valid));
    end

    pFDR = reshape(pFDRVec, size(p));
else
    pFDR = p;
end

%% Plot heatmap
imagesc(deltaBand);
axis tight;
set(gca, "YDir", "normal");

xticks(1:nDev);
xticklabels(devLabels);

yticks(1:nBand);
yticklabels(opts.bandNames);

xlabel("Target/standard ratio");
ylabel("Frequency band");

if opts.titleText ~= ""
    title(opts.titleText);
end

% cb = colorbar;
% cb.Label.String = "\Delta magnitude (deviant - standard)";

switch opts.climMode
    case "symmetric"
        lim = max(abs(deltaBand(:)), [], "omitnan");
        if lim > 0
            clim([-lim lim]);
        end
    case "auto"
        % keep MATLAB auto color range
end

box off;

%% Add values and significance marks
for iBand = 1:nBand
    for iDev = 1:nDev
        val = deltaBand(iBand, iDev);

        if isnan(val)
            continue;
        end

        txt = "";

        if opts.showText
            txt = sprintf("%.3g", val);
        end

        if opts.showStars
            starStr = local_p_to_star(pFDR(iBand, iDev));
            if starStr ~= ""
                if txt ~= ""
                    txt = txt + newline + starStr;
                else
                    txt = starStr;
                end
            end
        end

        if txt ~= ""
            text(iDev, iBand, txt, ...
                "HorizontalAlignment", "center", ...
                "VerticalAlignment", "middle", ...
                "FontSize", 10, ...
                "Color", "k");
        end
    end
end

%% Output
res = struct();
res.deltaBand = deltaBand;
res.deltaCh = deltaCh;
res.p = p;
res.pFDR = pFDR;
res.bandNames = opts.bandNames;
res.bandEdges = opts.bandEdges;
res.devLabels = devLabels;
res.timeWin = opts.timeWin;
res.chIdx = opts.chIdx;
res.test = opts.test;

end

%% Helper: BH-FDR correction
function pAdj = local_bh_fdr(p)
    p = p(:);
    [pSort, idx] = sort(p, "ascend");
    m = numel(pSort);

    qSort = pSort .* m ./ (1:m)';
    qSort = flipud(cummin(flipud(qSort)));
    qSort(qSort > 1) = 1;

    pAdj = nan(size(p));
    pAdj(idx) = qSort;
end

%% Helper: p-value to stars
function starStr = local_p_to_star(p)
    if isnan(p)
        starStr = "";
    elseif p < 0.001
        starStr = "***";
    elseif p < 0.01
        starStr = "**";
    elseif p < 0.05
        starStr = "*";
    else
        starStr = "";
    end
end