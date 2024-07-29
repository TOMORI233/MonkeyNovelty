clear; clc;

data = load("..\MAT Data\granger statistics\PE\dev\population\CC\7-10Freq Active\grangerstat.mat");
% data = load("..\MAT Data\granger statistics\PE\dev\population\XX\7-10Freq Active\grangerstat.mat");

%% 
topoSize = [8, 8]; % [nX, nY]
nperm = 1e3;

%% 
dirNames = data.dirNames;
nfreq = length(data.fRanges);
ntime = length(data.tRanges);
ndir = length(data.mask);
gMI = zeros(ndir, nfreq, ntime);
weightMat = cell(ndir, 1);
pSig = ones(ndir, nfreq, ntime);

for index = 1:ndir
    nch = size(data.(['perm_', dirNames{index}]), 1);
    weightMat{index} = rcWeightMat(topoSize);
end

for index = 1:ndir
    for fIndex = 1:nfreq
        for tIndex = 1:ntime
            gMI(index, fIndex, tIndex) = calGMI(data.mask{index}(:, fIndex, tIndex), ...
                                                weightMat{index});
            nch = size(data.mask{index}, 1);
            perm_gMI = zeros(nperm, 1);
            for pIndex = 1:nperm
                randord = randperm(nch, nch);
                perm_gMI(pIndex) = calGMI(data.mask{index}(randord, fIndex, tIndex), ...
                                          weightMat{index});
            end

            if ~isnan(gMI(index, fIndex, tIndex))
                pSig(index, fIndex, tIndex) = sum(perm_gMI > gMI(index, fIndex, tIndex)) / nperm;
            end
            
        end
    end
end

gMI_temp = squeeze(gMI(:, 3, end - 1));
gMI_p = squeeze(pSig(:, 3, end - 1));