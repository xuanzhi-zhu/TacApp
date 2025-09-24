classdef controller
    methods (Static)
        function out = C(eta)
            global lb_c ub_c
            out=(eta>=lb_c)&(eta<=ub_c);
        end
        function out = D(eta)
            global lb_c
            out=(eta<=lb_c);
        end
        function dchi = dynamics_flow(chi)
            global dim_n
            dchi=zeros(dim_n,1);
        end
        function next_chi = dynamics_jump(in)
            next_chi=in;
        end
        function u = output(x)
            global K
            u = -K*x;
        end          
    end
end