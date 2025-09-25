% Sparm: Sparse Matrix Multiplication Accelerator Implementation
% Based on "Sparm: A Sparse Matrix Multiplication Accelerator Supporting Multiple Dataflows"

classdef Sparm < handle
    properties
        % Hardware Configuration
        num_multipliers = 64;
        sta_fifo_size = 256;
        str_cache_size = 1024*1024; % 1MB
        psram_size = 256*1024; % 256KB
        bitindex_sram_size = 128*1024; % 128KB
        lookahead_fifo_size = 256;
        per_mult_fifo_size = 64;
        
        % Memory Components
        sta_fifo;           % Stationary matrix FIFO
        str_cache;          % Streaming matrix cache
        psram;              % Partial sum RAM
        bitindex_sram;      % Bit index SRAM
        lookahead_fifo;     % Look-ahead FIFO
        mult_fifos;         % Per-multiplier FIFOs
        
        % Control Units
        merge_manager;      % Merge manager for regularized merging
        rc_prefetcher;      % Row/column prefetcher
        
        % Performance Counters
        cycle_count = 0;
        dram_accesses = 0;
        cache_hits = 0;
        cache_misses = 0;
        blockage_count = 0;

        % Debuging support 
        debug = false;
    end
    
    methods
        function obj = Sparm()
            % Initialize Sparm accelerator
            obj.init_memory_components();
            obj.merge_manager = MergeManager(obj.num_multipliers);
            obj.rc_prefetcher = RCPrefetcher();
        end
        
        function init_memory_components(obj)
            % Initialize memory structures
            obj.sta_fifo = containers.Map();
            obj.str_cache = StrCache(obj.str_cache_size,'LFU');
            obj.psram = containers.Map();
            obj.bitindex_sram = containers.Map();
            obj.lookahead_fifo = {};
            obj.mult_fifos = cell(obj.num_multipliers, 1);
            for i = 1:obj.num_multipliers
                obj.mult_fifos{i} = {};
            end
        end
        
        function [C, performance] = spgemm(obj, A, B, dataflow)
            % Main SpGEMM operation
            % Inputs:
            %   A, B: sparse matrices
            %   dataflow: 'inner', 'outer', or 'gustavson'
            
            fprintf('Starting SpGEMM with %s dataflow\n', dataflow);
            obj.cycle_count = 0;
            obj.dram_accesses = 0;
            obj.cache_hits = 0;
            obj.cache_misses = 0;
            obj.blockage_count = 0;
            
            % Convert matrices to appropriate formats and compute bitindex
            % - Working for inner dataflow
            [A_fmt, B_fmt, bitindex_table] = obj.preprocess_matrices(A, B, dataflow);
           
            if obj.debug
                disp("A_fmt");disp(A_fmt);
                disp("B_fmt");disp(B_fmt);
                disp("bitindex_table");
               
                % Get all keys and values   
                allKeys = keys(bitindex_table);       % cell array of keys
                allValues = values(bitindex_table);   % cell array of values
                
                % Display each key-value pair
                for i = 1:length(allKeys)
                    fprintf('%s : ', allKeys{i});
                    disp(allValues{i});
                end
            end
            % Execute dataflow-specific computation
            switch lower(dataflow)
                case 'inner'
                    C = obj.inner_product_dataflow(A_fmt, B_fmt, bitindex_table);
                case 'outer'
                    C = obj.outer_product_dataflow(A_fmt, B_fmt, bitindex_table);
                case 'gustavson'
                    C = obj.gustavson_dataflow(A_fmt, B_fmt, bitindex_table);
                otherwise
                    error('Unknown dataflow: %s', dataflow);
            end
            


            if obj.debug
                disp("C");disp(C);
            end

            
            
            % Return performance metrics
            performance = struct(...
                'cycles', obj.cycle_count, ...
                'dram_accesses', obj.dram_accesses, ...
                'cache_hit_rate', obj.cache_hits / (obj.cache_hits + obj.cache_misses), ...
                'blockage_count', obj.blockage_count);
        end
        
        % It will be performed on Software
        function [A_fmt, B_fmt, bitindex_table] = preprocess_matrices(obj, A, B, dataflow)
            % Preprocess matrices and compute bitindex table
            
            switch lower(dataflow)
                case 'inner'
                    A_fmt = CSR(A);
                    B_fmt = CSC(B);
                case 'outer'
                    A_fmt = CSC(A);
                    B_fmt = CSR(B);
                case 'gustavson'
                    A_fmt = CSC(A);
                    B_fmt = CSR(B);
            end
            
            % Compute bitindex table for regularized merging
            bitindex_table = obj.compute_bitindex_table(A, B, dataflow);
            
            % Store in bitindex SRAM
            obj.bitindex_sram('table') = bitindex_table;
        end
        
        
        function bitindex_table = compute_bitindex_table(obj, A, B, dataflow)
            % Compute bitindex table for intersection-based merging
            [m, k] = size(A);
            [~, n] = size(B);
            
            bitindex_table = containers.Map();
            
            switch lower(dataflow)
                case 'inner'
                    % Row-column intersections
                    for i = 1:m
                        for j = 1:n
                            row_a = A(i, :) ~= 0;
                            col_b = B(:, j) ~= 0;
                            intersection = row_a & col_b';
                            if any(intersection)
                                key = sprintf('r%d_c%d', i, j);
                                bitindex_table(key) = find(intersection);
                            end
                        end
                    end
                    
                case {'outer', 'gustavson'}
                    % Compute intersections for partial sums
                    for ki = 1:k
                        col_a = A(:, ki) ~= 0;
                        row_b = B(ki, :) ~= 0;
                        if any(col_a) && any(row_b)
                            key = sprintf('k%d', ki);
                            bitindex_table(key) = struct('col_a', find(col_a), ...
                                                        'row_b', find(row_b));
                        end
                    end
            end
        end
        
 function C = inner_product_dataflow(obj, A_fmt, B_fmt, bitindex_table)
    % Inner-product dataflow implementation
    fprintf('Executing Inner-Product dataflow\n');
    
    % Get dimensions from CSR/CSC formats
    m = length(A_fmt.rowptr) - 1;  % number of rows in A
    n = length(B_fmt.colptr) - 1;  % number of columns in B
    C = zeros(m, n);
    
    % Process rows of A in batches
    rows_per_batch = min(obj.num_multipliers, m);
    num_batches = ceil(m / rows_per_batch);
    
    if obj.debug
        disp("rows_per_batch: ");disp(rows_per_batch)
        disp("num_batches: ");disp(num_batches);
    end

    for batch = 1:num_batches

        start_row = (batch - 1) * rows_per_batch + 1;
        end_row = min(batch * rows_per_batch, m);
        
        % Load rows into StaFIFO
        obj.load_sta_fifo(A_fmt, start_row, end_row);
        
        % Look ahead Fifo should compute the required columns of B 
        required_columns = obj.get_required_columns(start_row, end_row,bitindex_table);

        % Rc Prefetcher 
        obj.rc_prefetcher.prefetch_columns(B_fmt,required_columns,obj.str_cache)

        for j = 1:length(required_columns)
            obj.cycle_count = obj.cycle_count + 1;
            
            % Load column into multipliers
            str_cache_key = sprintf('col%d', required_columns(j));
            col_data = obj.str_cache.read_cache(str_cache_key);
            disp(col_data)
            
            % Compute dot products for current batch
            for i = start_row:end_row
                mult_id = i - start_row + 1;
                key = sprintf('r%d_c%d', i, required_columns(j));
                
                if isKey(bitindex_table, key)
                    k_indices = bitindex_table(key);
                    psum = 0;
                    
                    % Compute inner product
                    for k_idx = k_indices
                        row_start = A_fmt.rowptr(i);
                        row_end = A_fmt.rowptr(i + 1) - 1;
                        
                        if row_end >= row_start
                            % Find matching elements
                            a_indices = A_fmt.colindex(row_start:row_end);
                            a_values = A_fmt.values(row_start:row_end);
                            
                            a_pos = find(a_indices == k_idx, 1);
                            if ~isempty(a_pos)
                                % Get column j from B (CSC format) - 1-based indexing
                                col_start = B_fmt.colptr(required_columns(j));
                                col_end = B_fmt.colptr(required_columns(j) + 1) - 1;
                                
                                if col_end >= col_start
                                    b_indices = B_fmt.rowindex(col_start:col_end);
                                    b_values = B_fmt.values(col_start:col_end);
                                    
                                    b_pos = find(b_indices == k_idx, 1);
                                    if ~isempty(b_pos)
                                        psum = psum + a_values(a_pos) * b_values(b_pos);
                                    end
                                end
                            end
                        end
                    end
                    
                    C(i, required_columns(j)) = psum;  % Store result (including zeros for completeness)
                end
            end
        end
    end
end
        
        function C = outer_product_dataflow(obj, A_fmt, B_fmt, bitindex_table)
        end
        
        function C = gustavson_dataflow(obj, A_fmt, B_fmt, bitindex_table)
        end
        
        function load_sta_fifo(obj, matrix, start_row, end_row)
            % Load matrix rows into StaFIFO
            obj.dram_accesses = obj.dram_accesses + (end_row - start_row + 1);
            
            for i = start_row:end_row
                key = sprintf('row%d', i);
                row_start = matrix.rowptr(i);
                row_end = matrix.rowptr(i + 1)-1;
                
                if row_end > row_start
                    obj.sta_fifo(key) = struct(...
                        'cols', matrix.colindex(row_start:row_end), ...
                        'values', matrix.values(row_start:row_end));
                end
            end
        end
        
        function col_data = load_column(obj, matrix, col_idx)
            % Load matrix column (for CSC format)
            obj.dram_accesses = obj.dram_accesses + 1;
            
            col_start = matrix.colptr(col_idx) + 1;
            col_end = matrix.colptr(col_idx + 1);
            
            if col_end > col_start
                col_data = struct(...
                    'rows', matrix.rowindex(col_start:col_end), ...
                    'values', matrix.values(col_start:col_end));
            else
                col_data = struct('rows', [], 'values', []);
            end
        end
        
        function cached_row = get_cached_row(obj, matrix, row_idx)
            % Get row from cache or load from memory
            cache_key = sprintf('row%d', row_idx);
            
            if isKey(obj.str_cache, cache_key)
                obj.cache_hits = obj.cache_hits + 1;
                cached_row = obj.str_cache(cache_key);
            else
                obj.cache_misses = obj.cache_misses + 1;
                obj.dram_accesses = obj.dram_accesses + 1;
                
                row_start = matrix.rowptr(row_idx) + 1;
                row_end = matrix.rowptr(row_idx + 1);
                
                if row_end > row_start
                    cached_row = struct(...
                        'cols', matrix.colindex(row_start:row_end), ...
                        'values', matrix.values(row_start:row_end));
                    obj.str_cache(cache_key) = cached_row;
                else
                    cached_row = struct('cols', [], 'values', []);
                end
            end
        end

    function required_columns = get_required_columns(obj, start_row, end_row, bitindex_table)
    % Compute all unique columns of B needed for a batch of rows from A
    % using the precomputed bitindex table.
    %
    % Inputs:
    %   start_row       : first row of batch (1-based)
    %   end_row         : last row of batch (1-based)
    %   bitindex_table  : map containing required indices
    %
    % Output:
    %   required_columns : sorted array of unique column indices

    req_cols_set = [];

    % Iterate over all row-column keys in bitindex_table
    keys_list = keys(bitindex_table);

    for k = 1:length(keys_list)
        key = keys_list{k};
        
        % Parse the key to extract row and column
        if startsWith(key, 'r')
            % Format 'r{i}_c{j}'
            tokens = sscanf(key, 'r%d_c%d');
            row = tokens(1);
            col = tokens(2);

            % If row is within batch, include the column
            if row >= start_row && row <= end_row
                req_cols_set = [req_cols_set, col];
            end
        end
    end

    % Remove duplicates and sort
    required_columns = unique(req_cols_set);
end

    end
end