ccc;

FILENAMEs = dir("batch_Plot_granger_*.m");
% FILENAMEs = FILENAMEs(contains({FILENAMEs.name}, 'single'));
% FILENAMEs(contains({FILENAMEs.name}, 'single')) = [];

% move compare script to the end
% idx = contains({FILENAMEs.name}, "compare");
% temp = FILENAMEs(idx);
% FILENAMEs(idx) = [];
% FILENAMEs = [FILENAMEs; temp];

FILENAMEs = arrayfun(@(x) fullfile(x.folder, x.name), FILENAMEs, "UniformOutput", false);
script = cellcat(1, join(cellfun(@(x) ['run(''', x, ''');'], FILENAMEs, "UniformOutput", false), newline));

eval(script);
exit;