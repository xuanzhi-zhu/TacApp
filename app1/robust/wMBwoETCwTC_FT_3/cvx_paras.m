function [L_para,G_para]=cvx_paras(epsilon)
global A B K
A=[1.2943, 0.0163 0.6935, -0.5260;...
-0.0740, 0.5459, -0.0217, 0.0868;...
0.0986, 0.4490, 0.4520, 0.4733;...
-0.0049, 0.4488, 0.1104, 0.8062]; %plant 4*4
B=[0.0146, -0.1827;...
0.6413, 0.0038;...
0.3782, -0.3143;...
0.3777, -0.0320]; %4*2
K=[-0.3926, 0.6485, 0.2655, 7.2730;...
-12.2766, -0.0841, -4.2180, 4.2003];


aux_margin=0.1;

cvx_begin
    variable P(4,4) symmetric
    variable Q(4,4) symmetric
    variable X(4,4) symmetric
    minimize sigma_max(X)%reduce |X|=|PBK|
%     minimize -epsilon+(1/epsilon)*sigma_max(X)^2
    subject to
        P == semidefinite(4);
        Q == semidefinite(4);
        -Q-(P*A+A'*P-X-X')-aux_margin.*eye(4) == semidefinite(4);
%         lambda_min(Q)-norm(A-B*K)-epsilon-aux_margin == semidefinite(1);
        lambda_min(Q)>=norm(A-B*K)+aux_margin+epsilon;
cvx_end

L_para=sigma_max(B*K);
G_para=lambda_min(Q)-norm(A-B*K)-epsilon+1/epsilon*sigma_max(X)^2;

end
% ===
% aa = 0.5;
% ee = 0.5;
% 
% cvx_begin
%     variable Y(2,2) symmetric
%     variable J(1,2)
%     minimize trace_inv(Y)
%     subject to
%         [eye(2), zeros(2), A*Y-B*J; 
%          zeros(2), eye(2)./(aa+ee), Y;
%          Y*A'-J'*B', Y, -Y*A'+J'*B'-A*Y+B*J] == semidefinite(6)
% cvx_end
% 
% P = inv(Y);
% K = J*P;
% G_para = aa+max(svd(P*B*K))^2/ee;
% L_para = max(svd(B*K));
% ub_c = 1;
% lb_c = 0.1;