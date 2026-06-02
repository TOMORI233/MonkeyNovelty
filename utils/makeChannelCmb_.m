function channelcmb = makeChannelCmb_(areaSeed, seedCh, areaTarget, targetChs)
% odd rows:  seed -> target
% even rows: target -> seed

    nTarget = numel(targetChs);
    channelcmb = cell(nTarget * 2, 2);

    seedLabel = [areaSeed, '-', num2str(seedCh)];

    for i = 1:nTarget
        targetLabel = [areaTarget, '-', num2str(targetChs(i))];

        channelcmb{2 * i - 1, 1} = seedLabel;
        channelcmb{2 * i - 1, 2} = targetLabel;

        channelcmb{2 * i, 1} = targetLabel;
        channelcmb{2 * i, 2} = seedLabel;
    end
end