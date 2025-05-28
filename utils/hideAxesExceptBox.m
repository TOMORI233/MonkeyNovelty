function hideAxesExceptBox(ax, boxWidth)
    narginchk(1, 2);

    if nargin < 2
        boxWidth = 5;
    end

    for index = 1:numel(ax)
        title(ax(index), '');
        xlabel(ax(index), '');
        ylabel(ax(index), '');

        ax(index).TickLength = [0, 0];
        ax(index).XTick = [];
        ax(index).YTick = [];

        ax(index).Box = "on";
        ax(index).LineWidth = boxWidth;

        cb = findall(ax(index).Parent, 'Type', 'ColorBar');
        if ~isempty(cb)
            delete(cb);
        end
    end
end