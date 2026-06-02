function paths = sortCwtPathByChannel_(paths)
% Sort paths according to the last integer in filename.

    if isempty(paths)
        return;
    end

    chNum = nan(numel(paths), 1);

    for i = 1:numel(paths)
        [~, name, ~] = fileparts(paths{i});

        nums = regexp(name, '\d+', 'match');

        if isempty(nums)
            chNum(i) = i;
        else
            chNum(i) = str2double(nums{end});
        end
    end

    [~, ord] = sort(chNum);
    paths = paths(ord);
end