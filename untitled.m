function demo_sparm_various_sizes()
    fprintf('=== Sparm Accelerator Demo: Various Sizes & Sparsity ===\n');

    % Define test cases: [m, k, n, density]
    test_cases = {
        [4, 4, 4, 0.5];
        [8, 8, 8, 0.3];
        [16, 16, 16, 0.1];
        [32, 16, 24, 0.05];
        [64, 32, 64, 0.02];
    };

    % Loop over each test case
    for t = 1:length(test_cases)
        dims = test_cases{t};
        m = dims(1); k = dims(2); n = dims(3); density = dims(4);

        fprintf('\n--- Test Case %d: A(%dx%d), B(%dx%d), density=%.2f ---\n', ...
            t, m, k, k, n, density);

        % Generate random sparse matrices
        A = sprand(m, k, density);
        B = sprand(k, n, density);

        fprintf('Matrix A (sparse): %d nonzeros\n', nnz(A));
        fprintf('Matrix B (sparse): %d nonzeros\n', nnz(B));

        % Initialize Sparm accelerator
        sparm = Sparm();
        sparm.debug = false;  % Turn off debug for large matrices

        % Run SpGEMM
        [C, perf] = sparm.spgemm(A, B, 'inner');

        % Verify correctness
        C_ref = full(A * B);
        error = norm(full(C) - C_ref, 'fro');
        fprintf('Numerical error: %.2e\n', error);

        if error < 1e-10
            fprintf('✓ Results verified\n');
        else
            fprintf('✗ Results verification failed\n');
        end

        % Display performance metrics
        fprintf('Performance: cycles=%d, DRAM accesses=%d, cache hit rate=%.2f\n', ...
            perf.cycles, perf.dram_accesses, perf.cache_hit_rate);
    end

    fprintf('\n=== Demo Complete ===\n');
end

% Run the demo
demo_sparm_various_sizes();

