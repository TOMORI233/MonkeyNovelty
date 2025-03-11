ccc;

dataA1 = load("Prediction CC.mat");
dataA2 = load("Prediction XX.mat");
dataP1 = load("Prediction Passive CC.mat");
dataP2 = load("Prediction Passive XX.mat");

%%
figure;
mSubplot(1, 2, 1, "shape", "square-min");
X = cellfun(@(x, y) [x(1), y(1)], dataP1.p_fit_AC{1}, dataP2.p_fit_AC{1}, "uni", false);
Y = cellfun(@(x, y) [x(1), y(1)], dataA1.p_fit_AC{1}, dataA2.p_fit_AC{1}, "uni", false);
X = cell2mat(X); % [Attentive, Passive]
Y = cell2mat(Y);
G1 = [repmat({'Passive'}, [2 * size(X, 1), 1]); ...
      repmat({'Attentive'}, [2 * size(X, 1), 1])];
G2 = [repmat({'CC'}, [size(X, 1), 1]); ...
      repmat({'XX'}, [size(X, 1), 1]); ...
      repmat({'CC'}, [size(X, 1), 1]); ...
      repmat({'XX'}, [size(X, 1), 1])];
pAC = anovan([X(:); Y(:)], {G1, G2}, 'display', 'off');
[~, pAC1] = ttest(X(:, 1), Y(:, 1));
[~, pAC2] = ttest(X(:, 2), Y(:, 2));
X = X(:);
Y = Y(:);
scatter(X, Y, 100, "black");
syncXY;
addLines2Axes(gca);
xlabel("Tuning slope_{Passive}");
ylabel("Tuning slope_{Attentive}");
title(['AC | Two-way ANOVA p_{Context}=', num2str(pAC(1)), ', p_{Monkey}=', num2str(pAC(2))]);

mSubplot(1, 2, 2, "shape", "square-min");
X = cellfun(@(x, y) [x(1), y(1)], dataP1.p_fit_PFC{1}, dataP2.p_fit_PFC{1}, "uni", false);
Y = cellfun(@(x, y) [x(1), y(1)], dataA1.p_fit_PFC{1}, dataA2.p_fit_PFC{1}, "uni", false);
X = cell2mat(X); % [Attentive, Passive]
Y = cell2mat(Y);
G1 = [repmat({'Passive'}, [2 * size(X, 1), 1]); ...
      repmat({'Attentive'}, [2 * size(X, 1), 1])];
G2 = [repmat({'CC'}, [size(X, 1), 1]); ...
      repmat({'XX'}, [size(X, 1), 1]); ...
      repmat({'CC'}, [size(X, 1), 1]); ...
      repmat({'XX'}, [size(X, 1), 1])];
pPFC = anovan([X(:); Y(:)], {G1, G2}, 'display', 'off');
[~, pPFC1] = ttest(X(:, 1), Y(:, 1));
[~, pPFC2] = ttest(X(:, 2), Y(:, 2));
X = X(:);
Y = Y(:);
scatter(X, Y, 100, "black");
addLines2Axes(gca);
xlabel("Tuning slope_{Passive}");
ylabel("Tuning slope_{Attentive}");
title(['PFC | Two-way ANOVA p_{Context}=', num2str(pPFC(1)), ', p_{Monkey}=', num2str(pPFC(2))]);
