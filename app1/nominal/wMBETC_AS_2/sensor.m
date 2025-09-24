classdef sensor
    methods (Static)
        function dhx = dynamics_flow(hx,y,u)
            global A B H L
            dhx = A*hx+B*u+L*(y-H*hx);
        end
%         function [next_hx1,next_hx2] = dynamics_jump(x)
%             next_hx1=x;
%             next_hx2=x;
%         end

%         function [next_hx1,next_hx2] = dynamics_jump(hx1,hx2)
%             global inv_H1 inv_H2 dim_n
%             H2_aux=eye(dim_n)-inv_H1^(-1);
% %             next_hx1 = inv_H1\hx1+inv_H2\hx2;
%             next_hx1 = inv_H1\hx1+H2_aux*hx2;%!!use equality H1+H2=I to define H2d rather than numerically computing H2d
% %               next_hx1 = inv_H1^(-1)*hx1+inv_H2^(-1)*hx2;
%               next_hx2 = next_hx1;
%         end

%         function out = C(tau,q)
%             global tau_max q_max
%             if (tau <= tau_max) && (q <= q_max)
%                 out = 1;
%             else
%                 out = 0;
%             end
%         end
%         function out = D(tau,q)
%             global tau_max q_max
%             if (tau >= tau_max) && (q < q_max)
%                 out = 1;
%             else
%                 out = 0;
%             end
%         end
    end
end