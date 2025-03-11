ccc;

% FILENAMEs = dir("batch_Gen_cwt_*.m");
FILENAMEs = dir("batch_Gen_granger_*.m");
% FILENAMEs = dir("batch_Plot_granger_*.m");

% FILENAMEs = FILENAMEs(contains({FILENAMEs.name}, 'single'));
% FILENAMEs(contains({FILENAMEs.name}, 'single')) = [];

% move compare script to the end
% idx = contains({FILENAMEs.name}, "compare");
% temp = FILENAMEs(idx);
% FILENAMEs(idx) = [];
% FILENAMEs = [FILENAMEs; temp];

FILENAMEs = arrayfun(@(x) fullfile(x.folder, x.name), FILENAMEs, "UniformOutput", false);
temp = join(cellfun(@(x) ['run(''', x, ''');'], FILENAMEs, "UniformOutput", false), newline);
script = cat(1, temp{:});

eval(script);
exit;