function all_idx = get_idx(lims)
    if size(lims,1) > 2, lims = lims'; end
    all_idx = [];
    for i=1:size(lims,2)
        all_idx = [all_idx lims(1,i):lims(2,i)];
    end
end