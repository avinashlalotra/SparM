% RC Prefetcher Class
% 
% Attributes
% @prefetch_buffer : Not used for now
% @prefetch_history : Not used for now . Can be used for debuging.
%
% Methods
% @prefetch_rows
%   @matrix : Represents the Compressed sparse matrix stored in Off Chip Memory
%   @row_indixes : They will be provided by Look Ahead FIFO while transfering other Matrix to staFIFO 
%   @cache : This is the strCache
%
% @prefetch_columns
%   @matrix : Represents the Compressed sparse matrix stored in Off Chip Memory
%   @col_indixes : They will be provided by Look Ahead FIFO while transfering other Matrix to staFIFO 
%   @cache : This is the strCache
%
% Description
% This class simulates the behaviour of RC prefetcher in 
%               S. Luo, B. Wang, Y. Shi, X. Zhang, Q. Xue, and S. Ma,
%               “Sparm: A sparse matrix multiplication accelerator supporting multiple dataflows,”
%               in 2024 IEEE 35th International Conference on Application-specific Systems,
%               Architectures and Processors (ASAP), Changsha, China, 
%                   2024, pp. 978–985, doi: 10.1109/ASAP61560.2024.00034.
% Authors
% 
%

classdef RCPrefetcher < handle
    properties
        prefetch_buffer
        prefetch_history
    end
    
    methods
        function obj = RCPrefetcher()
            obj.prefetch_buffer = containers.Map();
            obj.prefetch_history = {};
        end
        
        function prefetch_rows(obj, matrix, row_indices, cache)
            % Prefetch rows for Gustavson dataflow

            for i = 1:length(row_indices)
                row_idx = row_indices(i);
                cache_key = sprintf('col%d', row_idx);

                if ~isKey(cache, cache_key)
                    row_start = matrix.rowptr(row_idx);
                    row_end = matrix.rowptr(row_idx + 1) -1;

                    if row_end >= row_start
                        data = struct(...
                            'cols', matrix.colindex(row_start:row_end), ...
                            'values', matrix.values(row_start:row_end));
                        cache.write_cache(cache_key, data);
                    end
                end
            end
        end
        
        function prefetch_columns(obj, matrix, col_indices, cache)
            % Prefetch columns for inner-product dataflow
            % matrix is in off Chip Memory
            % col_indices are given by Look Ahead FIFO
            % cache is the strBCache

            for i = 1:length(col_indices)
                col_idx = col_indices(i);
                cache_key = sprintf('col%d', col_idx);
                
                % fetch the data if it is not in cache 
                if ~isKey(cache.cache, cache_key)
                    %col_ptr(j) is the offset of column j’s first element.
                    col_start = matrix.colptr(col_idx);

                    % and the end will be the nxt element - 1 as 2:2 is 2 and 2:3 is [2 3]
                    col_end = matrix.colptr(col_idx + 1)-1;
                    
                    if col_end >= col_start  % Avoid empty fetches
                        data = struct(...
                            'rows', matrix.rowindex(col_start:col_end), ...
                            'values', matrix.values(col_start:col_end));
                        cache.write_cache(cache_key, data);
                    end
                end
            end
        end
    end
end
