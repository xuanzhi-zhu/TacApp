classdef plant
    methods (Static)
        function dx = dynamics(x,u)
            global A B
            dx = A*x + B*u;
        end
        function y = output(x)
            global H
            y = H*x;
        end
    end
end

