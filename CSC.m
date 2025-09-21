classdef CSC
    properties
        values       % Non-zero values
        rowindex    % Row indices of non-zero values
        colptr    % Column pointer array
        m
        n
        nnz
    end
    
    methods
        % Constructor: compress matrix to CSC
        function obj = CSC(A)
            [nRows, nCols] = size(A);
            nnz_count = nnz(A);
            
            obj.values = zeros(1, nnz_count);
            obj.rowindex = zeros(1, nnz_count);
            obj.colptr = zeros(1,nCols + 1);
            
            obj.m = nRows;
            obj.n = nCols;
            obj.nnz = length(obj.values);


            idx = 1;
            for j = 1:nCols
                obj.colptr(j) = idx;  % start index for column j
                for i = 1:nRows
                    if A(i,j) ~= 0
                        obj.values(idx) = A(i,j);
                        obj.rowindex(idx) = i;
                        idx = idx + 1;
                    end
                end
            end
            obj.colptr(nCols + 1) = idx; % last entry = nnz + 1
        end
        
        % Reconstruct the original matrix
        function fullA = reconstruct(obj)
            nRows = obj.nRows;
            nCols = length(obj.col_Ptr) - 1;
            fullA = zeros(nRows, nCols);
            
            for j = 1:nCols
                start_idx = obj.col_Ptr(j);
                end_idx = obj.col_Ptr(j+1) - 1;
                for k = start_idx:end_idx
                    row = obj.row_Ind(k);
                    fullA(row, j) = obj.data(k);
                end
            end
        end
    end
end
