classdef ETM
    methods (Static)
        function out = C(hx1,hx2,xs)
            global delta
            if norm(xs-hx1)<=delta
                out = 1;
            else
                out = 0;
            end
        end
        function out = D(hx1,hx2,xs)
            global delta
            if norm(xs-hx1)>=delta
                out = 1;
            else
                out = 0;
            end
        end
    end
end

