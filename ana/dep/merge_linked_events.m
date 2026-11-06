function [A_new, mergeID] = merge_linked_events(A, B)

    % A: 2xN or 3xN matrix of intervals
    % B: 2xM matrix of reference intervals
    % If A has a third row, only intervals marked with 1
    % can be merged with their immediately previous neighbor.
    %
    % mergeID: Original event indices. Events belonging to the
    % same merged interval share the same ID.

    hasFlags = size(A,1) == 3;

    if hasFlags
        flags = A(3,:);
        A = A(1:2,:);
    end

    % Initialize original event IDs
    mergeID = 1:size(A,2);
    currentIdx = 1:size(A,2);

    i = 1;

    while i < size(A,2)

        % Find intervals in B overlapping A(:,i) and A(:,i+1)
        overlap_i = find(A(1,i) <= B(2,:) & A(2,i) >= B(1,:));
        overlap_next = find(A(1,i+1) <= B(2,:) & A(2,i+1) >= B(1,:));

        % Check whether both A intervals overlap the same B interval
        common = intersect(overlap_i, overlap_next);

        % Check whether the next interval is eligible for merging
        canMerge = ~hasFlags || flags(i+1) == 1;

        if ~isempty(common) && canMerge

            % Merge intervals, preserving original boundaries
            A(:,i) = [A(1,i); A(2,i+1)];

            % Assign the same ID to both original events
            mergeID(mergeID == currentIdx(i+1)) = currentIdx(i);
            currentIdx(i+1) = [];

            % Remove the merged interval
            A(:,i+1) = [];

            if hasFlags
                flags(i+1) = [];
            end

        else
            i = i + 1;
        end
    end

    if hasFlags
        A_new = [A; flags];
    else
        A_new = A;
    end

end