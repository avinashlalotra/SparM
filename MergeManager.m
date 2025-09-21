% Merge Manager Class
classdef MergeManager < handle
    properties
        num_multipliers
        fifo_states
    end
    
    methods
        function obj = MergeManager(num_mult)
            obj.num_multipliers = num_mult;
            obj.fifo_states = containers.Map();
        end
        
        function control_merge(obj, bitindex_table, dataflow)
            % Control regularized merging based on bitindex table
            switch lower(dataflow)
                case 'inner'
                    obj.merge_inner_product(bitindex_table);
                case 'outer'
                    obj.merge_outer_product(bitindex_table);
                case 'gustavson'
                    obj.merge_gustavson(bitindex_table);
            end
        end
        
        function merge_inner_product(obj, bitindex_table)
            % Merge for inner-product dataflow
            keys = bitindex_table.keys;
            for i = 1:length(keys)
                k_indices = bitindex_table(keys{i});
                % Control FIFO reads for matching k values
                for k_idx = k_indices
                    obj.read_matching_fifos(k_idx);
                end
            end
        end
        
        function merge_outer_product(obj, bitindex_table)
            % Merge for outer-product dataflow
            keys = bitindex_table.keys;
            for i = 1:length(keys)
                % Sequential merging of partial sums
                obj.merge_k_iteration(str2double(keys{i}(2:end)));
            end
        end
        
        function merge_gustavson(obj, bitindex_table)
            % Merge for Gustavson dataflow
            % Similar to inner-product but per row
            obj.merge_inner_product(bitindex_table);
        end
        
        function read_matching_fifos(obj, k_id)
            % Read FIFOs with matching K ID
            for i = 1:obj.num_multipliers
                fifo_key = sprintf('fifo%d_k%d', i, k_id);
                if isKey(obj.fifo_states, fifo_key)
                    % Process FIFO data
                    obj.fifo_states.remove(fifo_key);
                end
            end
        end
        
        function merge_k_iteration(obj, k)
            % Merge partial sums for k iteration
            % Implementation for outer-product merging
        end
    end
end

