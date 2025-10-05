classdef CSR
    properties ( Access = public )
        values
        colindex
        rowptr
    end

    properties ( Access = private )
        m               {mustBeInteger}
        n               {mustBeInteger}
        nnz             {mustBeInteger}
    end
    
    methods
        function obj = CSR(A)
            [obj.m, obj.n] = size(A);
            obj.nnz = nnz(A);
          
            obj.values = zeros(1, obj.nnz);
            obj.colindex = zeros(1, obj.nnz);
            obj.rowptr = zeros(1,obj.m + 1);

            idx = 1;
            for i = 1:obj.m
                obj.rowptr(i) = idx;
                for j = 1:obj.n
                    if A(i,j) ~= 0
                        obj.values(idx) = A(i,j);
                        obj.colindex(idx) = j;
                        idx = idx + 1;
                    end
                end
            end
            obj.rowptr(obj.m + 1) = idx;
        end

         % Reconstruct the original matrix
        function fullA = reconstruct(obj)
            fullA = zeros(obj.m, obj.n);
            
            for i = 1:obj.m
                start_idx = obj.rowptr(i);
                end_idx = obj.rowptr(i+1) - 1;
                for k = start_idx:end_idx
                    col = obj.colindex(k);
                    fullA(i, col) = obj.values(k);
                end
            end
        end
    end
end
