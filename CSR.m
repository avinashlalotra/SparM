classdef CSR
    properties
        values
        colindex
        rowptr
        m
        n
        nnz
    end
    
    methods
        function obj = CSR(A)
            [row, col] = size(A);
            nnz_count = nnz(A);
          
            obj.values = zeros(1, nnz_count);
            obj.colindex = zeros(1, nnz_count);
            obj.rowptr = zeros(1,row + 1);
            obj.m = row;
            obj.n = col;
            obj.nnz = length(obj.values);

            idx = 1;
            for i = 1:row
                obj.rowptr(i) = idx;
                for j = 1:col
                    if A(i,j) ~= 0
                        obj.values(idx) = A(i,j);
                        obj.colindex(idx) = j;
                        idx = idx + 1;
                    end
                end
            end
            obj.rowptr(row + 1) = idx;
        end

         % Reconstruct the original matrix
        function fullA = reconstruct(obj)
            nRows = length(obj.row_Ptr) - 1;
            nCols = obj.nCols;
            fullA = zeros(nRows, nCols);
            
            for i = 1:nRows
                start_idx = obj.row_Ptr(i);
                end_idx = obj.row_Ptr(i+1) - 1;
                for k = start_idx:end_idx
                    col = obj.col_Ind(k);
                    fullA(i, col) = obj.data(k);
                end
            end
        end
    end
end
