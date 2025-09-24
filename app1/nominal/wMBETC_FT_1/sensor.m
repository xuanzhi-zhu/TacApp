classdef sensor
    methods (Static)
        function [dhx1,dhx2] = dynamics_flow(hx1,hx2,y,u)
            global A B H L1 L2
            dhx1 = A*hx1+B*u+L1*(y-H*hx1);
            dhx2 = A*hx2+B*u+L2*(y-H*hx2);
        end
        function [next_hx1,next_hx2] = dynamics_jump(x)
            next_hx1=x;
            next_hx2=x;
        end
%         function [next_hx1,next_hx2] = dynamics_jump(hx1,hx2)
%             global inv_H1 inv_H2 dim_n
%             H2_aux=eye(dim_n)-inv_H1^(-1);
% %             next_hx1 = inv_H1\hx1+inv_H2\hx2;
%             next_hx1 = inv_H1\hx1+H2_aux*hx2;%!!use equality H1+H2=I to define H2d rather than numerically computing H2d
% %               next_hx1 = inv_H1^(-1)*hx1+inv_H2^(-1)*hx2;
%               next_hx2 = next_hx1;
%         end
        function out = C(tau,q)
            global tau_max q_max
            if (tau <= tau_max) && (q <= q_max)
                out = 1;
            else
                out = 0;
            end
        end
        function out = D(tau,q)
            global tau_max q_max
            if (tau >= tau_max) && (q < q_max)
                out = 1;
            else
                out = 0;
            end
        end
    end
end