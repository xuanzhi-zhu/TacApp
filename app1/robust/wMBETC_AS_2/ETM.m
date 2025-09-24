classdef ETM
    methods (Static)
        function out = C(hx,xs)
            global delta
            if norm(xs-hx)<=delta
                out = 1;
            else
                out = 0;
            end
        end
        function out = D(hx,xs)
            global delta
            if norm(xs-hx)>=delta
                out = 1;
            else
                out = 0;
            end
        end
    end
end

