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
        cache_size 
        policy       
    end
    
    methods 

        % Constructor
        function obj = StrCache(obj,cache_size, policy)

            obj.cache_size = cache_size;
            obj.policy = policy;

        end

        function [data, hit] = read_cache(obj, key)
        end

        
        function write_cache(obj, key, data)
        end

    end
    
end

