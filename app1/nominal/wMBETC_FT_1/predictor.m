classdef predictor
    methods (Static)
        function dxs = dynamics_flow(xs,u)
            global A B
            dxs = A*xs+B*u;
        end
        function next_xs = dynamics_jump(hx1,hx2)
            next_xs = hx1;
        end
    end
end