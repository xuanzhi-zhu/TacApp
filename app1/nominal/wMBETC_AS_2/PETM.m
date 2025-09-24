classdef PETM
    methods (Static)
%         function next_q = dynamics_jump(q)
%             global q_max
%             next_q = mod(q,q_max)+1;
%         end
        function out = C(timer)
            global timer_max
            if timer<=timer_max
                out = 1;
            else
                out = 0;
            end
        end
        function out = D(timer)
            global timer_max
            if timer>=timer_max
                out = 1;
            else
                out = 0;
            end
        end
    end
end

