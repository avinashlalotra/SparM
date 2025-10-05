classdef Log < handle
    properties
        entries   % struct array: each entry has label, raw, text
    end
    
    methods
        function obj = Log()
            obj.entries = struct('label', {}, 'raw', {}, 'text', {});
        end
        
        function add(obj, label, data)
            % If only a label was given, treat it as a message
            if nargin < 3
                raw = [];
                txt = evalc('disp(label)');
                lbl = '';
            else
                raw = data;
                lbl = label;
                txt = sprintf('%s:\n', label);
                txt = [txt evalc('disp(data)')];
            end
            
            % Append to entries
            newEntry = struct('label', lbl, 'raw', raw, 'text', txt);
            obj.entries(end+1) = newEntry;
        end
        
        function print(obj)
            fprintf('=== Debug Log ===\n');
            for i = 1:numel(obj.entries)
                fprintf('%s\n', obj.entries(i).text);
            end
        end
        
        function clear(obj)
            obj.entries = struct('label', {}, 'raw', {}, 'text', {});
        end
        
        function export(obj, filename)
            fid = fopen(filename, 'w');
            if fid == -1, error('Cannot open file: %s', filename); end
            for i = 1:numel(obj.entries)
                fprintf(fid, '%s\n', obj.entries(i).text);
            end
            fclose(fid);
        end
    end
end
