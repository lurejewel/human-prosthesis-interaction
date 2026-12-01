classdef (Abstract) Base_optimization < handle
    %BASE_OPTIMIZATION 此处显示有关此类的摘要
    %   此处显示详细说明

    properties
        optParaNum % number of parameters to be optimized
        optParaRecord % record of history of parameters to be optimized: best fitness and the corresponding parameters, and the iteration when it occured
        core % intrinsic parameters of the optimization method
    end

    methods (Abstract)
        update_core(obj) % update optPara and hyperPara
    end
end

