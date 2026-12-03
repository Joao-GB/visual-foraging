function allResults = parallel_glme_bootstrap(workerID, nIter)
% PARALLEL_GLME_BOOTSTRAP Runs GLME bootstrap across multiple headless MATLAB workers
% without requiring the Parallel Computing Toolbox.
%
% USAGE (run with no arguments from MATLAB):
%   results = parallel_glme_bootstrap();

    %% ====================================================================
    %  1. USER CONFIGURATION (Edit this section for your model & data)
    %  ====================================================================
    totalBootstraps = 1000;   % Total bootstrap iterations desired
    numWorkers      = 4;      % 4 workers is optimal for 8 cores / 16 GB RAM
                              % (leaves RAM headroom and avoids OS thrashing)
    
    dataFile        = 'mydata.mat'; % File containing your table variable 'data'
    formula         = 'y ~ x1 + x2 + (1|group)';
    distribution    = 'Binomial';
    
    %% ====================================================================
    %  2. WORKER MODE (Executed automatically by background MATLAB instances)
    %  ====================================================================
    if nargin > 0
        % Ensure unique, reproducible random numbers per worker
        rng(workerID * 1000, 'twister');
        
        % Restrict each worker to 2 computational threads so 4 workers x 2 threads = 8 cores
        maxNumCompThreads(2);
        
        % Load data
        loaded = load(dataFile, 'data');
        data = loaded.data;
        nRows = height(data);
        
        % Pre-allocate output (store only coefficients, NOT full GLME objects, to save RAM)
        % Run one dry fit or inspect size if needed; cell array is safest for variable sizes
        workerResults = cell(nIter, 1);
        
        for i = 1:nIter
            % Resample rows with replacement (change to cluster resampling if needed)
            idx = randi(nRows, nRows, 1);
            bootData = data(idx, :);
            
            % Fit GLME ('Laplace' is fastest; suppress warnings if desired)
            glme = fitglme(bootData, formula, ...
                'Distribution', distribution, ...
                'FitMethod', 'Laplace');
            
            % Extract only what you need (e.g., fixedEffects, randomEffects, etc.)
            workerResults{i} = fixedEffects(glme)';
        end
        
        % Save partial results to disk
        outFile = sprintf('temp_boot_worker_%d.mat', workerID);
        save(outFile, 'workerResults');
        return; % Exit worker function
    end

    %% ====================================================================
    %  3. MASTER MODE (Orchestrates workers, waits, and combines results)
    %  ====================================================================
    fprintf('Starting parallel bootstrap (%d iterations across %d workers)...\n', ...
        totalBootstraps, numWorkers);
    tic;
    
    % Clean up any leftover temp files from previous runs
    delete('temp_boot_worker_*.mat');
    
    % Calculate iterations per worker (handles remainders cleanly)
    baseIter = floor(totalBootstraps / numWorkers);
    remainder = mod(totalBootstraps, numWorkers);
    
    % Launch background MATLAB workers via Windows PowerShell
    scriptDir = fileparts(mfilename('fullpath'));
    if isempty(scriptDir), scriptDir = pwd; end
    
    for w = 1:numWorkers
        itersForThisWorker = baseIter + (w <= remainder);
        
        % Build MATLAB command for the worker
        matlabCmd = sprintf('cd(''%s''); parallel_glme_bootstrap(%d, %d);', ...
            scriptDir, w, itersForThisWorker);
        
        % Launch minimized/hidden background MATLAB process on Windows
        sysCmd = sprintf('start /B "" matlab -batch "%s"', matlabCmd);
        system(sysCmd);
    end
    
    % Wait for all workers to finish by polling for their output files
    fprintf('Workers launched. Waiting for completion...\n');
    expectedFiles = arrayfun(@(w) sprintf('temp_boot_worker_%d.mat', w), ...
        1:numWorkers, 'UniformOutput', false);
    
    while true
        pause(2); % Check every 2 seconds (minimal CPU overhead)
        doneCount = sum(cellfun(@isfile, expectedFiles));
        if doneCount == numWorkers
            break;
        end
    end
    
    % Pause briefly to ensure file handles are fully closed by OS
    pause(0.5);
    
    % Load and combine results from all workers
    combinedCell = {};
    for w = 1:numWorkers
        tmp = load(expectedFiles{w}, 'workerResults');
        combinedCell = [combinedCell; tmp.workerResults]; %#ok<AGROW>
        delete(expectedFiles{w}); % Remove temporary file
    end
    
    % Convert cell array of row vectors into a clean matrix [totalBootstraps x nCoefs]
    allResults = cell2mat(combinedCell);
    
    fprintf('Done! Completed %d bootstraps in %.1f seconds.\n', ...
        size(allResults, 1), toc);
end
