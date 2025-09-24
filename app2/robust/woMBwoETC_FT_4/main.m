%state=z,omega, z:in 3d-sphere of radius of 1, input u
close all
clear all

rng('shuffle')

global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con perturbation
alpha_obs1=1/3;%in (0,1/2)
alpha_obs2=2*alpha_obs1;
beta_con1=1/3;%in (0,1)
beta_con2=(2-2*beta_con1)/(2-beta_con1);
delta_obs=1/2;%in (0,1)
delta_con=1/2;%in (0,1)
perturbation=1e-3;%1e-3

%%%==================================================================================================
TSPAN = [0 100];
JSPAN = [0 100];
rule  = 1;
q_0=quatnormalize([1,1,-1,1]);%q_0=quatnormalize([-1,0,0,1]);
omega_0=[2;-2;2];%omega_0=[-0.5;0.5;0.5];[1;1;1]
h_con_0=1;%+1 or -1
hq_0=quatnormalize([1,0,0,0]);
homega_0=zeros(3,1);
% h_obs_0=1;%+1 or -1
x_0 = [q_0';omega_0;h_con_0;hq_0';homega_0];

[V_con_0,~] = fcn_V_con(x_0);
Vtest_con_0= V_con_0;

[V_obs_0,~] = fcn_V_obs(x_0);
Vtest_obs_0= V_obs_0;

timer_aux_0=0;

% %UPPER BOUND for the settling time:
% c1=1-delta;
% c2=1-alpha/2;
% Ts_upper=1/(c1*(1-c2))*V_0.^(1-c2);

options = odeset('AbsTol',1e-9,'RelTol',1e-9,'InitialStep',eps,'MaxStep',1e-3);%

[t,j,xi] = HyEQsolver(@F,@G,@C,@D,[x_0;V_con_0;Vtest_con_0;V_obs_0;Vtest_obs_0;timer_aux_0],TSPAN,JSPAN,rule,options,'ode45');%options


out_Gc_woETC=zeros(length(t),1);%controller event
out_Gso1_woETC=zeros(length(t),1);%observer event

for i=1:1:length(t)
    
    q=transpose(xi(i,1:4));
    omega=transpose(xi(i,5:7));
    h_con=xi(i,8);
    hq=transpose(xi(i,9:12));
    homega=transpose(xi(i,13:15));
    
    out_Gc_woETC(i)=((h_con.*q'*[1;0;0;0])<=-delta_con);
    out_Gso1_woETC(i)=((q'*hq)<=-delta_obs);
end

err_con_q=xi(:,8).*xi(:,1:4)-ones(length(t),1)*[1,0,0,0];
err_con_qo=xi(:,8).*xi(:,9:12)-ones(length(t),1)*[1,0,0,0];
err_con_omega=xi(:,5:7);
err_con_omegao=xi(:,13:15);
norm_err_2=sum(err_con_q.^2,2)+sum(err_con_qo.^2,2)...
         +sum(err_con_omega.^2,2)+sum(err_con_omegao.^2,2);
norm_err=norm_err_2.^(1/2);

plot(t,norm_err);set(gca, 'YScale', 'log')

t_rob_woMBwoETC_FT=t;
j_rob_woMBwoETC_FT=j;
xi_rob_woMBwoETC_FT=xi;
norm_err_rob_woMBwoETC_FT=norm_err;

save data_rob_woMBwoETC_FT t_rob_woMBwoETC_FT j_rob_woMBwoETC_FT xi_rob_woMBwoETC_FT norm_err_rob_woMBwoETC_FT

% % save data_woETC t j xi
% 
% figure(1)
% err_obs_q=quatmultiply(xi(:,1:4),quatconj(xi(:,9:12)))-ones(length(t),1)*[1,0,0,0];
% plot(t,sum(err_obs_q.^2,2).*(1/2))
% legend('|q\circ hq*-(1,0,0,0)|')
% set(gca, 'YScale', 'log')
% 
% figure(2)
% err_obs_omega=xi(:,5:7)-xi(:,13:15);
% plot(t,sum(err_obs_omega.^2,2).*(1/2))
% legend('|\omega-\hat{omega}|')
% set(gca, 'YScale', 'log')
% 
% figure(3)
% err_con_q=xi(:,8).*xi(:,1:4)-ones(length(t),1)*[1,0,0,0];
% plot(t,sum(err_con_q.^2,2).*(1/2))
% legend('|(x_c*q)-(1,0,0,0)|')
% set(gca, 'YScale', 'log')
% 
% figure(4)
% err_con_omega=xi(:,5:7);
% plot(t,sum(err_con_omega.^2,2).*(1/2))
% legend('|\omega|')
% set(gca, 'YScale', 'log')
% 
% figure(5)
% plot(t,abs(xi(:,16)),t,abs(xi(:,17)))
% legend('V_{con}','Vtest_{con}')
% set(gca, 'YScale', 'log')
% 
% figure(6)
% plot(t,abs(xi(:,18)),t,abs(xi(:,19)))
% legend('V_{obs}','Vtest_{obs}')
% set(gca, 'YScale', 'log')
% 
% figure(7)
% plot(t,j)
% legend('j')
% set(gca, 'YScale', 'linear')


function dxi = F(xi)
global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con perturbation
    
    timer_aux=xi(20);

    xi=xi+perturbation.*sin(timer_aux).*[zeros(4,1);ones(3,1);0;zeros(4,1);ones(3,1);0;0;0;0;0];
q=xi(1:4);
omega=xi(5:7);
h_con=xi(8);
hq=xi(9:12);
homega=xi(13:15);
% h_obs=xi(16);
V_con=xi(16);
Vtest_con=xi(17);
V_obs=xi(18);
Vtest_obs=xi(19);


    u = -fcn_kappa(h_con.*q,beta_con1)-fcn_sgn(homega,beta_con2);%q is available, omega not
    
    dq = fcn_E(q)*omega;
    domega = u;

    q_obs_err=quatmultiply(quatconj(hq'),q');
%     R=quat2rotm(quatconj(q_obs_err));
    q_obs_err=q_obs_err';
    
%     dhq = fcn_E(hq)*(homega+R*fcn_kappa(h_obs.*q_obs_err,alpha_obs1));
%     dhomega = R*u + fcn_skew(homega)*R*fcn_kappa(h_obs.*q_obs_err,alpha_obs1) + R*fcn_kappa(h_obs.*q_obs_err,alpha_obs2);
    dhq = fcn_E(hq)*(homega+fcn_kappa(q_obs_err,alpha_obs1));
    dhomega = u + fcn_kappa(q_obs_err,alpha_obs2);
    
    dh_con=0;
%     dh_obs=0;
    
%     [~,gradV_con] = fcn_V_con(xi(1:16));
%     dV_con = gradV_con'*[dq;domega;dh_con];
%     dVtest_con = -omega'*fcn_sgn(omega,beta_con2);%
    dV_con=0;
    dVtest_con=0;%not the same form as the controller alone case, since the controller law depends on homega now
    
    
%     [~,gradV_obs] = fcn_V_obs(xi(1:16));
%     dV_obs = gradV_obs'*[dq;domega;dhq;dhomega;dh_obs];
%     dVtest_obs = -transpose(fcn_kappa(h_obs.*q_obs_err,alpha_obs2))*fcn_kappa(h_obs.*q_obs_err,alpha_obs1);%
    dV_obs=0;
    dVtest_obs=0;
    
    dtimer_aux=1;
    
    dxi = [dq;domega;dh_con;dhq;dhomega;dV_con;dVtest_con;dV_obs;dVtest_obs;dtimer_aux];
    
    dxi=dxi+perturbation.*sin(timer_aux).*[zeros(4,1);ones(3,1);0;zeros(4,1);ones(3,1);0;0;0;0;0];;
end

function next_xi = G(xi)
global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con perturbation
    
    timer_aux=xi(20);

    xi=xi+perturbation.*sin(timer_aux).*[zeros(4,1);ones(3,1);0;zeros(4,1);ones(3,1);0;0;0;0;0];;
q=xi(1:4);
omega=xi(5:7);
h_con=xi(8);
hq=xi(9:12);
homega=xi(13:15);
% h_obs=xi(16);
V_con=xi(16);
Vtest_con=xi(17);
V_obs=xi(18);
Vtest_obs=xi(19);
timer_aux=xi(20);
    
    next_x_con = [q;omega;-h_con;hq;homega];
%     [next_V_con,~] = fcn_V_con(next_x_con);
    next_V_con=0;
%     V_con_delta=2/(2-beta_con1)*((2+2*delta_con)^(1-beta_con1/2)-(2-2*delta_con)^(1-beta_con1/2));
%     next_Vtest_con = Vtest_con-V_con_delta;
        next_Vtest_con=Vtest_con;
    
    next_x_obs = [q;omega;h_con;-hq;homega];
%     [next_V_obs,~] = fcn_V_obs(next_x_obs);
    next_V_obs=0;
%     V_obs_delta=2/(2-alpha_obs2)*((2+2*delta_obs)^(1-alpha_obs2/2)-(2-2*delta_obs)^(1-alpha_obs2/2));
%     next_Vtest_obs = Vtest_obs-V_obs_delta;
        next_Vtest_obs=Vtest_obs;

    next_xi_con = [next_x_con;next_V_con;next_Vtest_con;V_obs;Vtest_obs];
    next_xi_obs = [next_x_obs;V_con;Vtest_con;next_V_obs;next_Vtest_obs];
    
%     next_xi_vec2=[next_xi_con next_xi_obs];
%     
%     I2=round(1+rand(1,1));%1 or 2
    
    if (h_con.*q'*[1;0;0;0])<=-delta_con
        out_con=1;
    else
        out_con=0;
    end

    if (q'*hq)<=-delta_obs
        out_obs=1;
    else
        out_obs=0;
    end
    
%     if (out_con==1)&&(out_obs==0)
%         next_xi=next_xi_con;
%     elseif (out_con==0)&&(out_obs==1)
%         next_xi=next_xi_obs;
%     else
%         next_xi=next_xi_vec2(:,I2); 
%     end

%randomly choosing one jump
    jump_choices=[out_con out_obs];
    next_X_choices=[next_xi_con next_xi_obs];

    jump_active=find(jump_choices==1);%indices of active jumps
    No_jump_active=length(jump_active);%number of active jumps
    I=round(1+(No_jump_active-1)*rand(1,1));%a random number in {1,2,..., No_jump_active}
    next_X_choices_active=next_X_choices(:,jump_active);%active jump maps
    next_xi=next_X_choices_active(:,I);
    
    next_xi = [next_xi;timer_aux]+perturbation.*sin(timer_aux).*[zeros(4,1);ones(3,1);0;zeros(4,1);ones(3,1);0;0;0;0;0];;
end

function out = C(xi)
global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con perturbation
    
    timer_aux=xi(20);

    xi=xi+perturbation.*sin(timer_aux).*[zeros(4,1);ones(3,1);0;zeros(4,1);ones(3,1);0;0;0;0;0];;
q=xi(1:4);
omega=xi(5:7);
h_con=xi(8);
hq=xi(9:12);
homega=xi(13:15);
% h_obs=xi(16);
V_con=xi(16);
Vtest_con=xi(17);
V_obs=xi(18);
Vtest_obs=xi(19);

if (h_con.*q'*[1;0;0;0])>=-delta_con
    out_con=1;
else
    out_con=0;
end

if (q'*hq)>=-delta_obs
    out_obs=1;
else
    out_obs=0;
end

out=out_con&out_obs;
end

function out = D(xi)
global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con perturbation
    
    timer_aux=xi(20);

    xi=xi+perturbation.*sin(timer_aux).*[zeros(4,1);ones(3,1);0;zeros(4,1);ones(3,1);0;0;0;0;0];;
q=xi(1:4);
omega=xi(5:7);
h_con=xi(8);
hq=xi(9:12);
homega=xi(13:15);
% h_obs=xi(16);
V_con=xi(16);
Vtest_con=xi(17);
V_obs=xi(18);
Vtest_obs=xi(19);

if (h_con.*q'*[1;0;0;0])<=-delta_con
    out_con=1;
else
    out_con=0;
end

if (q'*hq)<=-delta_obs
    out_obs=1;
else
    out_obs=0;
end

out=out_con|out_obs;
end

function out=fcn_sgn(z,alpha)
    out=sign(z).*(abs(z)).^alpha;
end
% function out=fcn_sgn(z)
% if z~=0
%     out=sign(z);
% else
%     out=-1+2*rand(1,1);
% end
% end


function [val,grad] = fcn_V_obs(x)
global alpha_obs2
q=x(1:4);
omega=x(5:7);
h_con=x(8);
hq=x(9:12);
homega=x(13:15);
% h_obs=x(16);

val=2/(2-alpha_obs2)*(2-2.*q'*hq)^(1-alpha_obs2/2)+0.5.*(omega-homega)'*(omega-homega);
aux=(2-2.*q'*hq)^(alpha_obs2/2);
% if abs(p.*q'*hq-1)>=eps
if q'*hq<1
    grad=[-2.*hq./aux;omega-homega;-2.*q./aux;homega-omega;0];
else
    grad=[zeros(4,1);omega-homega;zeros(4,1);homega-omega;0];
end
end

function [val,grad] = fcn_V_con(x)
global beta_con1
q=x(1:4);
omega=x(5:7);
h_con=x(8);

val=2/(2-beta_con1)*(2-2*h_con*q(1))^(1-beta_con1/2)+0.5.*omega'*omega;
aux=(2-2*h_con*q(1))^(beta_con1/2);
% if abs(p.*q'*hq-1)>=eps
if h_con*q(1)<1
    grad=[-2.*h_con.*[1;0;0;0]./aux;omega;0];
else
    grad=[zeros(4,1);omega;0];
end
end

function val = fcn_E(q)
q_bar=q(2:4);
S=fcn_skew(q_bar);
val=0.5.*[-transpose(q_bar);q(1).*eye(3)+S];
end

function val = fcn_skew(x)
val=[0,-x(3),x(2);...
    x(3),0,-x(1);...
    -x(2),x(1),0];
end

function val = fcn_kappa(v,c)
%     if abs(v(1)-1)>=eps
    if v(1)<1
        val=(2-2*v(1)).^(-c/2).*v(2:4);
    else
        val=zeros(3,1);
    end
end