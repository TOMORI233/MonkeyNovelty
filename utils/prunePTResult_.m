function res = prunePTResult_(res, saveSinglePerm)
% Remove unnecessary large fields from mu_granger_wavelet_pt output.

    removeFields = ["dGC_obs_full", "resSTD", "resDEV", "opts"];

    for i = 1:numel(removeFields)
        fn = removeFields(i);
        if isfield(res, fn)
            res = rmfield(res, fn);
        end
    end

    if saveSinglePerm
        if isfield(res, "dGC_perm")
            res.dGC_perm = single(res.dGC_perm);
        end
        if isfield(res, "dGC_obs")
            res.dGC_obs = single(res.dGC_obs);
        end
        if isfield(res, "p_left")
            res.p_left = single(res.p_left);
        end
        if isfield(res, "p_right")
            res.p_right = single(res.p_right);
        end
        if isfield(res, "p_both")
            res.p_both = single(res.p_both);
        end
    end
end