function idx = makeUnionIndex_(axisVec, ranges)
% Return union index of axisVec within n x 2 ranges.

    axisVec = axisVec(:);

    if isempty(ranges)
        idx = (1:numel(axisVec))';
        return;
    end

    ranges = sort(ranges, 2);

    mask = false(numel(axisVec), 1);

    for i = 1:size(ranges, 1)
        lo = ranges(i, 1);
        hi = ranges(i, 2);

        mask = mask | (axisVec >= lo & axisVec <= hi);
    end

    idx = find(mask);

    if isempty(idx)
        error("No axis sample falls within the requested ranges.");
    end
end