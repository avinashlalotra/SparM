% StrCache 
%
% Attributes
% @cache_size                        Maximum number of entries
% @policy                            Replacement policy ('LRU', 'FIFO', 'Random', 'LFU')
%
% Methods
% @readCache
%   @key                             Unique key to of requested data
%   @data                            Requested Data
%   @hit                             1 if hit else 0 for miss
%
% @writecache
%   @key                             Unique Key 
%   @data                            Corresponding data
%
% 

classdef StrCache < handle
    properties
        cache_size   % Maximum number of entries
        policy       % Replacement policy: 'LRU', 'FIFO', 'Random', 'LFU'
        cache        % containers.Map for storing key-data pairs
        access_order % Array to track access order (for LRU, FIFO)
        freq_map     % containers.Map for LFU frequencies
    end
    
    methods
        % Constructor
        function obj = StrCache(cache_size, policy)
            obj.cache_size = cache_size;
            obj.policy = policy;
            obj.cache = containers.Map('KeyType','char','ValueType','any');
            obj.access_order = {};
            obj.freq_map = containers.Map('KeyType','char','ValueType','double');
        end
        
        % Read from cache
        function [data, hit] = read_cache(obj, key)
            if isKey(obj.cache, key)
                data = obj.cache(key);
                hit = 1;
                
                % Update access tracking depending on policy
                switch obj.policy
                    case 'LRU'
                        % Move key to the end (most recently used)
                        obj.access_order(cellfun(@(x) strcmp(x,key), obj.access_order)) = [];
                        obj.access_order{end+1} = key;
                    case 'LFU'
                        obj.freq_map(key) = obj.freq_map(key) + 1;
                end
            else
                data = [];
                hit = 0;
            end
        end
        
        % Write into cache
        function write_cache(obj, key, data)
            if isKey(obj.cache, key)
                % Update existing key
                obj.cache(key) = data;
                switch obj.policy
                    case 'LRU'
                        % Move key to end
                        obj.access_order(cellfun(@(x) strcmp(x,key), obj.access_order)) = [];
                        obj.access_order{end+1} = key;
                    case 'LFU'
                        obj.freq_map(key) = obj.freq_map(key) + 1;
                end
            else
                % If full, evict according to policy
                if length(obj.cache) >= obj.cache_size
                    obj.evict();
                end
                % Insert new key
                obj.cache(key) = data;
                switch obj.policy
                    case {'LRU','FIFO'}
                        obj.access_order{end+1} = key;
                    case 'LFU'
                        obj.freq_map(key) = 1;
                end
            end
        end
        
        % Eviction helper
        function evict(obj)
            switch obj.policy
                case 'FIFO'
                    evict_key = obj.access_order{1};
                    obj.access_order(1) = [];
                case 'LRU'
                    evict_key = obj.access_order{1}; % least recently used
                    obj.access_order(1) = [];
                case 'Random'
                    keys = obj.cache.keys;
                    idx = randi(length(keys));
                    evict_key = keys{idx};
                case 'LFU'
                    freqs = cell2mat(values(obj.freq_map));
                    keys = obj.freq_map.keys;
                    [~,idx] = min(freqs);
                    evict_key = keys{idx};
                    remove(obj.freq_map, evict_key);
                otherwise
                    error('Unknown policy');
            end
            remove(obj.cache, evict_key);
        end
    end
end

