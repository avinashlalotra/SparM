
% Demo function
function demo_sparm()
    % Demo of Sparm accelerator
    fprintf('=== Sparm Accelerator Demo ===\n');
    
    % Create test matrices
    m = 4; k = 4; n = 4;

    fprintf('Matrix dimensions: A(%dx%d), B(%dx%d)\n', m, k, k, n);
    A = [ 1 0 0 2; 0 0 3 4;0 0 0 2;0 0 0 1];
    B = [2 0 0 0 ; 1 0 0 2;0 0 4 0; 0 2 0 0];
    % Display the created matrices
    fprintf('Matrix A:\n');
    disp(A);
    fprintf('Matrix B:\n');
    disp(B);
    
    
    % Initialize Sparm accelerator
    sparm = Sparm();
    sparm.debug = true;
    
    % Test different dataflows
    dataflows = {'inner'};% 'outer', 'gustavson'};
    
    for i = 1:length(dataflows)
        fprintf('\n--- Testing %s dataflow ---\n', dataflows{i});
        
        tic;
        [C, perf] = sparm.spgemm(A, B, dataflows{i});
       
        elapsed = toc;
        
        fprintf('Execution time: %.3f seconds\n', elapsed);
        fprintf('Simulation cycles: %d\n', perf.cycles);
        fprintf('DRAM accesses: %d\n', perf.dram_accesses);
        fprintf('Cache hit rate: %.2f%%\n', perf.cache_hit_rate * 100);
        fprintf('Blockages: %d\n', perf.blockage_count);
        
        % Verify correctness
        disp("Expected Result:\n")
        C_ref = A * B
        
        error = norm(full(C - C_ref), 'fro');
        fprintf('Numerical error: %.2e\n', error);
        
        if error < 1e-10
            fprintf('✓ Results verified\n');
        else
            fprintf('✗ Results verification failed\n');
        end
    end
    
    fprintf('\n=== Demo Complete ===\n');
end

% Run demo
demo_sparm();