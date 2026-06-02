function res = summarizeSlopeReduction(slopeA, slopeP, areaName)
%SUMMARIZESLOPEREDUCTION Quantify passive reduction of repetition-rate slope.
%
% slopeA: behavioral/active slope
% slopeP: passive slope
%
% Output includes:
%   allChannels:
%       mean slopes across all included paired channels
%   activeEnhancementChannels:
%       mean slopes across channels with positive behavioral slope

    slopeA = slopeA(:);
    slopeP = slopeP(:);

    valid = ~isnan(slopeA) & ~isnan(slopeP);
    slopeA = slopeA(valid);
    slopeP = slopeP(valid);

    res = struct();
    res.area = areaName;
    res.n = numel(slopeA);

    % ============================================================
    % 1) All included channels
    % This matches Fig. 6C and repeated-measures ANOVA.
    % ============================================================
    meanA = mean(slopeA, "omitnan");
    meanP = mean(slopeP, "omitnan");
    delta = meanA - meanP;

    if meanA == 0
        reductionPct = NaN;
    else
        reductionPct = delta / abs(meanA) * 100;
    end

    res.allChannels = struct();
    res.allChannels.meanBehavioral = meanA;
    res.allChannels.meanPassive = meanP;
    res.allChannels.deltaBehavioralMinusPassive = delta;
    res.allChannels.reductionPctRelativeToBehavioral = reductionPct;
    res.allChannels.medianBehavioral = median(slopeA, "omitnan");
    res.allChannels.medianPassive = median(slopeP, "omitnan");

    % Paired t-test for reference
    [~, pPair, ~, statsPair] = ttest(slopeA, slopeP);
    res.allChannels.pPairedT = pPair;
    res.allChannels.tStat = statsPair.tstat;
    res.allChannels.df = statsPair.df;

    % ============================================================
    % 2) Active-enhancement channels only
    % This is useful if the text specifically says
    % "repetition enhancement strength".
    % ============================================================
    idxEnhA = slopeA > 0;

    meanA_enh = mean(slopeA(idxEnhA), "omitnan");
    meanP_enh = mean(slopeP(idxEnhA), "omitnan");
    delta_enh = meanA_enh - meanP_enh;

    if meanA_enh == 0
        reductionPct_enh = NaN;
    else
        reductionPct_enh = delta_enh / abs(meanA_enh) * 100;
    end

    res.activeEnhancementChannels = struct();
    res.activeEnhancementChannels.n = sum(idxEnhA);
    res.activeEnhancementChannels.meanBehavioral = meanA_enh;
    res.activeEnhancementChannels.meanPassive = meanP_enh;
    res.activeEnhancementChannels.deltaBehavioralMinusPassive = delta_enh;
    res.activeEnhancementChannels.reductionPctRelativeToBehavioral = reductionPct_enh;

    if sum(idxEnhA) >= 2
        [~, pPairEnh, ~, statsPairEnh] = ttest(slopeA(idxEnhA), slopeP(idxEnhA));
        res.activeEnhancementChannels.pPairedT = pPairEnh;
        res.activeEnhancementChannels.tStat = statsPairEnh.tstat;
        res.activeEnhancementChannels.df = statsPairEnh.df;
    else
        res.activeEnhancementChannels.pPairedT = NaN;
        res.activeEnhancementChannels.tStat = NaN;
        res.activeEnhancementChannels.df = NaN;
    end

    % ============================================================
    % Print summary
    % ============================================================
    fprintf("\n===== %s | Passive reduction in 2-Hz-band magnitude slope =====\n", areaName);

    fprintf("All included channels, matching Fig. 6C:\n");
    fprintf("n = %d\n", res.n);
    fprintf("Behavioral mean slope = %.4f\n", res.allChannels.meanBehavioral);
    fprintf("Passive mean slope    = %.4f\n", res.allChannels.meanPassive);
    fprintf("Behavioral - Passive  = %.4f\n", res.allChannels.deltaBehavioralMinusPassive);
    fprintf("Reduction relative to behavioral = %.1f%%\n", ...
        res.allChannels.reductionPctRelativeToBehavioral);
    fprintf("Paired t-test: t(%d) = %.2f, p = %.4g\n", ...
        res.allChannels.df, res.allChannels.tStat, res.allChannels.pPairedT);

    fprintf("\nActive-enhancement channels only, behavioral slope > 0:\n");
    fprintf("n = %d\n", res.activeEnhancementChannels.n);
    fprintf("Behavioral mean slope = %.4f\n", res.activeEnhancementChannels.meanBehavioral);
    fprintf("Passive mean slope    = %.4f\n", res.activeEnhancementChannels.meanPassive);
    fprintf("Behavioral - Passive  = %.4f\n", ...
        res.activeEnhancementChannels.deltaBehavioralMinusPassive);
    fprintf("Reduction relative to behavioral = %.1f%%\n", ...
        res.activeEnhancementChannels.reductionPctRelativeToBehavioral);
    fprintf("Paired t-test: t(%d) = %.2f, p = %.4g\n", ...
        res.activeEnhancementChannels.df, ...
        res.activeEnhancementChannels.tStat, ...
        res.activeEnhancementChannels.pPairedT);
end