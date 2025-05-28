function idx = matIndex(sz, dir)
    idx = false(sz);

    if strcmpi(dir, 'right')

        for i = 1:sz
            idx(i, i + 1:end) = true;
        end

    elseif strcmpi(dir, 'left')

        for i = 1:sz
            idx(i, 1:i - 1) = true;
        end

    elseif strcmpi(dir, 'diagonal')

        for i = 1:sz
            idx(i, i) = true;
        end
        
    end

    return;
end