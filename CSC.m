classdef CSC
    properties ( Access = public )
        values       % Non-zero values
        rowindex     % Row indices of non-zero values
        colptr       % Column pointer array
    end

    properties ( Access = private )
        m               {mustBeInteger}
        n               {mustBeInteger}
        nnz             {mustBePositive}
    end
    
    methods
        % Constructor: compress matrix to CSC
        function obj = CSC(A)
            [obj.m, obj.n] = size(A);
            obj.nnz = nnz(A);
            obj.values = zeros(1, obj.nnz);
            obj.rowindex = zeros(1, obj.nnz);
            obj.colptr = zeros(1,obj.n + 1);
            

            idx = 1;
            for j = 1:obj.n
                obj.colptr(j) = idx;  % start index for column j
                for i = 1:obj.m
                    if A(i,j) ~= 0
                        obj.values(idx) = A(i,j);
                        obj.rowindex(idx) = i;
                        idx = idx + 1;
                    end
                end
            end
            obj.colptr(obj.n + 1) = idx; % last entry = nnz + 1
        end
        
        % Reconstruct the original matrix
        function fullA = reconstruct(obj)
            fullA = zeros(obj.m, obj.n);
            
            for j = 1:obj.n
                start_idx = obj.colptr(j);
                end_idx = obj.colptr(j+1) - 1;
                for k = start_idx:end_idx
                    row = obj.rowindex(k);
                    fullA(row, j) = obj.values(k);
                end
            end
        end
    end
end
