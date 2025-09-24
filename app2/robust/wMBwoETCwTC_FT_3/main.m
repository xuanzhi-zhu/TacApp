%to satisfy the definition of As where \xo\in\Pi(x), if we stick to the
%older method of letting \xo=(hq,homega,qo,tau), then we have a problem in
%defining \Pi since (hq,homega) converges to (qo*hq,omega) that depends on
%\xo. Instead, let \xo=(qo*hq,homega,tau) and define the quantity qo*hq as
%a new state

%Transmit hq may not work, we should transmit q instead!

%this is because after convergence of hq=h_con*q, ETC triggers so that
%qs=hq=h_obs*q, now the control law
%u=-fcn_kappa(h_con*qs)-...=-fcn_kappa(h_con*h_obs*q)-..., which may not control the
%plant well, since the nominal plant needs u=-fcn_kappa(h_con*q)-

%state=z,omega, z:in 3d-sphere of radius of 1, input u
close all
clear all

rng('shuffle')

global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con delta_etc tau_ub timer_max perturbation
alpha_obs1=1/3;%in (0,1/2)
alpha_obs2=2*alpha_obs1;
beta_con1=1/3;%in (0,1)
beta_con2=(2-2*beta_con1)/(2-beta_con1);
delta_obs=1/2;%in (0,1)
delta_con=1/2;%in (0,1)
delta_etc=1;%>0
tau_ub=5;%counter upper bound>0
timer_max=5;
perturbation=1e-3;

%%%==================================================================================================
TSPAN = [0 100];
JSPAN = [0 1000];
rule  = 1;
q_0=quatnormalize([1,1,-1,1]);%q_0=quatnormalize([-1,0,0,1]);
omega_0=[2;-2;2];%omega_0=[-0.5;0.5;0.5];[1;1;1]
h_con_0=1;%+1 or -1
hq_0=quatnormalize([1,0,0,0]);
homega_0=zeros(3,1);
qs_0=quatnormalize([1,0,0,0]);%synthetic
omegas_0=zeros(3,1);%synthetic
tau_0=0;%counter
timer_0=0;
timer_aux_0=0;

xi_0 = [q_0';omega_0;h_con_0;hq_0';homega_0;qs_0';omegas_0;tau_0;timer_0;timer_aux_0];

% [V_con_0,~] = fcn_V_con(x_0);
% Vtest_con_0= V_con_0;
% 
% [V_obs_0,~] = fcn_V_obs(x_0);
% Vtest_obs_0= V_obs_0;

% %UPPER BOUND for the settling time:
% c1=1-delta;
% c2=1-alpha/2;
% Ts_upper=1/(c1*(1-c2))*V_0.^(1-c2);

% options = odeset('AbsTol',1e-5,'RelTol',1e-8);
options = odeset('AbsTol',1e-9,'RelTol',1e-9,'InitialStep',eps,'MaxStep',1e-3);

% [t,j,xi] = HyEQsolver(@F,@G,@C,@D,[x_0;V_con_0;Vtest_con_0;V_obs_0;Vtest_obs_0],TSPAN,JSPAN,rule,options);
[t,j,xi] = HyEQsolver(@F,@G,@C,@D,xi_0,TSPAN,JSPAN,rule,options,'ode45');

out_Gc=zeros(length(t),1);%controller event
out_Gso1=zeros(length(t),1);%observer event
% out_Gso2=zeros(length(t),1);%sod
% out_Gso3=zeros(length(t),1);%\tau
out_Gsoetc=zeros(length(t),1);%etc
for i=1:1:length(t)
    
    q=transpose(xi(i,1:4));
    % omega=transpose(xi(i,5:7));
    h_con=xi(i,8);
    hq=transpose(xi(i,9:12));
%     homega=transpose(xi(i,13:15));
    qs=transpose(xi(i,16:19));
%     omegas=transpose(xi(i,20:22));
%     tau=xi(i,23);
    timer=xi(i,24);
    
    out_Gc(i)=((h_con.*qs'*[1;0;0;0])<=-delta_con);
    out_Gso1(i)=((q'*hq)<=-delta_obs);
%     out_Gso2(i)=(norm(homega-omegas)>=delta_etc);
%     out_Gso3(i)=(tau>=tau_ub);
    out_Gsoetc(i)=(timer>=timer_max);
end

err_con_q=xi(:,8).*xi(:,1:4)-ones(length(t),1)*[1,0,0,0];
err_con_qs=xi(:,8).*xi(:,16:19)-ones(length(t),1)*[1,0,0,0];
err_con_qo=xi(:,8).*xi(:,9:12)-ones(length(t),1)*[1,0,0,0];
% norm_err_con_q=sum(err_con_q.^2,2).^(1/2);
% norm_err_con_qs=sum(err_con_qs.^2,2).^(1/2);
% norm_err_con_qo=sum(err_con_qo.^2,2).^(1/2);
err_con_omega=xi(:,5:7);
err_con_omegas=xi(:,20:22);
err_con_omegao=xi(:,13:15);
% norm_err_omega=sum(err_con_omega.^2,2).^(1/2);
% norm_err_omegas=sum(err_con_omegas.^2,2).^(1/2);
% norm_err_omegao=sum(err_con_omegao.^2,2).^(1/2);
norm_err_2=sum(err_con_q.^2,2)+sum(err_con_qs.^2,2)+sum(err_con_qo.^2,2)...
         +sum(err_con_omega.^2,2)+sum(err_con_omegas.^2,2)+sum(err_con_omegao.^2,2);
norm_err=norm_err_2.^(1/2);

plot(t,norm_err);set(gca, 'YScale', 'log')

t_rob_wMBwoETCwTC_FT=t;
j_rob_wMBwoETCwTC_FT=j;
xi_rob_wMBwoETCwTC_FT=xi;
% outc2p_rob_wMBETC_FT=outc2p;
% outobs_rob_wMBETC_FT=outobs;
outs2c_rob_wMBwoETCwTC_FT=out_Gsoetc;
norm_err_rob_wMBwoETCwTC_FT=norm_err;

save data_rob_wMBwoETCwTC_FT t_rob_wMBwoETCwTC_FT j_rob_wMBwoETCwTC_FT xi_rob_wMBwoETCwTC_FT outs2c_rob_wMBwoETCwTC_FT norm_err_rob_wMBwoETCwTC_FT

% save data t j xi out_Gc out_Gso1 out_Gso2 out_Gso3 out_Gsoetc

% figure(1)
% err_obs_q=quatmultiply(xi(:,1:4),quatconj(xi(:,9:12)))-ones(length(t),1)*[1,0,0,0];
% plot(t,sum(err_obs_q.^2,2).*(1/2))
% legend('|q\circ hq*-(1,0,0,0)|')%hq reprents q_o*hq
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
% legend('|(p*q)-(1,0,0,0)|')
% set(gca, 'YScale', 'log')
% 
% figure(4)
% err_con_omega=xi(:,5:7);
% plot(t,sum(err_con_omega.^2,2).*(1/2))
% legend('|\omega|')
% set(gca, 'YScale', 'log')
% 
% figure(5)
% err_con_qs=xi(:,8).*xi(:,16:19)-ones(length(t),1)*[1,0,0,0];
% plot(t,sum(err_con_qs.^2,2).*(1/2))
% legend('|(p*q_s)-(1,0,0,0)|')
% set(gca, 'YScale', 'log')
% 
% figure(6)
% err_con_omegas=xi(:,20:22);
% plot(t,sum(err_con_omegas.^2,2).*(1/2))
% legend('|\omega_s|')
% set(gca, 'YScale', 'log')


% figure(5)
% plot(t,abs(xi(:,17)),t,abs(xi(:,18)))
% legend('V_{con}','Vtest_{con}')
% set(gca, 'YScale', 'log')
% 
% figure(5)
% plot(t,abs(xi(:,19)),t,abs(xi(:,20)))
% legend('V_{obs}','Vtest_{obs}')
% set(gca, 'YScale', 'log')

% figure(5)
% plot(t,j)
% legend('j')
% set(gca, 'YScale', 'linear')


function dxi = F(xi)
global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con delta_etc perturbation
    
    timer_aux=xi(25);

    xi=xi+perturbation.*sin(timer_aux).*[ones(22,1);0;0;0];
q=xi(1:4);
omega=xi(5:7);
h_con=xi(8);
hq=xi(9:12);
homega=xi(13:15);
qs=xi(16:19);
omegas=xi(20:22);
tau=xi(23);
timer=xi(24);
% V_con=xi(17);
% Vtest_con=xi(18);
% V_obs=xi(19);
% Vtest_obs=xi(20);

    u = -fcn_kappa(h_con.*qs,beta_con1)-fcn_sgn(omegas,beta_con2);%transmit q and homega to update qs and omegas
    
    dq = fcn_E(q)*omega;
    domega = u;

    q_obs_err=quatmultiply(quatconj(hq'),q');
%     R=quat2rotm(quatconj(q_obs_err));
    q_obs_err=q_obs_err';
    
%     dhq = fcn_E(hq)*(homega+R*fcn_kappa(h_obs.*q_obs_err,alpha_obs1));
%     dhomega = R*u + fcn_skew(homega)*R*fcn_kappa(h_obs.*q_obs_err,alpha_obs1) + R*fcn_kappa(h_obs.*q_obs_err,alpha_obs2);
    dhq = fcn_E(hq)*(homega+fcn_kappa(q_obs_err,alpha_obs1));%!!!!
    dhomega = u + fcn_kappa(q_obs_err,alpha_obs2);
    
    dh_con=0;
%     dh_obs=0;
    
    dqs=fcn_E(qs)*omegas;
    domegas=u;
    
    dtau=1;
    
    dtimer=1;
    
    dtimer_aux = 1;
    
%     [~,gradV_con] = fcn_V_con(xi(1:16));
%     dV_con = gradV_con'*[dq;domega;dh_con];
%     dVtest_con = -omega'*fcn_sgn(omega,beta_con2);%
%     dV_con=0;
%     dVtest_con=0;%not the same form as the controller alone case, since the controller law depends on homega now
    
    
%     [~,gradV_obs] = fcn_V_obs(xi(1:16));
%     dV_obs = gradV_obs'*[dq;domega;dhq;dhomega;dh_obs];
%     dVtest_obs = -transpose(fcn_kappa(h_obs.*q_obs_err,alpha_obs2))*fcn_kappa(h_obs.*q_obs_err,alpha_obs1);%
%     dV_obs=0;
%     dVtest_obs=0;
    
%     dxi = [dq;domega;dh_con;dhq;dhomega;dh_obs;dV_con;dVtest_con;dV_obs;dVtest_obs];
    dxi = [dq;domega;dh_con;dhq;dhomega;dqs;domegas;dtau;dtimer;dtimer_aux];
    
    dxi=dxi+perturbation.*sin(timer_aux).*[ones(22,1);0;0;0];
end

function next_xi = G(xi)
global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con delta_etc tau_ub timer_max perturbation
    
    timer_aux=xi(25);

    xi=xi+perturbation.*sin(timer_aux).*[ones(22,1);0;0;0];
    
q=xi(1:4);
omega=xi(5:7);
h_con=xi(8);
hq=xi(9:12);
homega=xi(13:15);
qs=xi(16:19);
omegas=xi(20:22);
tau=xi(23);
timer=xi(24);
timer_aux=xi(25);
% V_con=xi(17);
% Vtest_con=xi(18);
% V_obs=xi(19);
% Vtest_obs=xi(20);
    
%     next_x_con = [q;omega;-h_con;hq;homega;h_obs];
%     [next_V_con,~] = fcn_V_con(next_x_con);
%     V_con_delta=2/(2-beta_con1)*((2+2*delta_con)^(1-beta_con1/2)-(2-2*delta_con)^(1-beta_con1/2));
%     next_Vtest_con = Vtest_con-V_con_delta;
%     
%     next_x_obs = [q;omega;h_con;hq;homega;-h_obs];
%     [next_V_obs,~] = fcn_V_obs(next_x_obs);
%     V_obs_delta=2/(2-alpha_obs2)*((2+2*delta_obs)^(1-alpha_obs2/2)-(2-2*delta_obs)^(1-alpha_obs2/2));
%     next_Vtest_obs = Vtest_obs-V_obs_delta;
    
%     next_xi_con = [next_x_con;next_V_con;next_Vtest_con;V_obs;Vtest_obs];
%     next_xi_obs = [next_x_obs;V_con;Vtest_con;next_V_obs;next_Vtest_obs];
    
    next_xi_con = [q;omega;-h_con;hq;homega;qs;omegas;tau;timer];
    next_xi_obs = [q;omega;h_con;-hq;homega;qs;omegas;tau;timer];%!!!!
    next_xi_timer = [q;omega;h_con;hq;homega;q;homega;0;0];%reset timer (tau is not useful)
%     next_xi_etc = [q;omega;h_con;hq;homega;q;homega;tau];%transmit q and homega to update qs and omegas
%     next_xi_tau = [q;omega;h_con;hq;homega;q;homega;0];%transmit q and homega to update qs and omegas, and reset counter

%     next_xi_vec_co=[next_xi_con next_xi_obs];
%     next_xi_vec_ce=[next_xi_con next_xi_etc];
%     next_xi_vec_ct=[next_xi_con next_xi_tau];
%     next_xi_vec_oe=[next_xi_obs next_xi_etc];
%     next_xi_vec_ot=[next_xi_obs next_xi_tau];
%     next_xi_vec_et=[next_xi_etc next_xi_tau];
%     next_xi_vec_coe=[next_xi_con next_xi_obs next_xi_etc];
%     next_xi_vec_cot=[next_xi_con next_xi_obs next_xi_tau];
%     next_xi_vec_cet=[next_xi_con next_xi_etc next_xi_tau];
%     next_xi_vec_oet=[next_xi_obs next_xi_etc next_xi_tau];
%     next_xi_vec_coet=[next_xi_con next_xi_obs next_xi_etc next_xi_tau];
%     
%     I2=round(1+rand(1,1));%1 or 2
%     I3=round(1+2*rand(1,1));%1 or 2 or 3
%     I4=round(1+3*rand(1,1));%1 or 2 or 3 or 4
    
    if (h_con.*qs'*[1;0;0;0])<=-delta_con%here use synthetic state
        out_con=1;
    else
        out_con=0;
    end

    if (q'*hq)<=-delta_obs%!!!!
        out_obs=1;
    else
        out_obs=0;
    end
    
%     %difference between homega and omegas
%     diff_hq_qs=quatmultiply(quatconj(hq'),qs');
%     diff_hq_qs=norm(diff_hq_qs'-[1;0;0;0]);
%     diff_ho_os=norm(homega-omegas);
%     diff=diff_hq_qs+diff_ho_os;
%     if norm(homega-omegas)>=delta_etc
%         out_etc=1;
%     else
%         out_etc=0;
%     end
%     
%     if tau>=tau_ub
%         out_tau=1;
%     else
%         out_tau=0;
%     end
    if timer>=timer_max
        out_timer=1;
    else
        out_timer=0;
    end
   
    %randomly choosing one jump
    jump_choices=[out_con out_obs out_timer];
    next_X_choices=[next_xi_con next_xi_obs next_xi_timer];

    jump_active=find(jump_choices==1);%indices of active jumps
    No_jump_active=length(jump_active);%number of active jumps
    I=round(1+(No_jump_active-1)*rand(1,1));%a random number in {1,2,..., No_jump_active}
    next_X_choices_active=next_X_choices(:,jump_active);%active jump maps
    next_xi=next_X_choices_active(:,I);
    
    next_xi = [next_xi;timer_aux]+perturbation.*sin(timer_aux).*[ones(22,1);0;0;0];
%     if (out_con==1)&&(out_obs==0)&&(out_etc==0)&&(out_tau==0)
%         next_xi=next_xi_con;
%     elseif (out_con==0)&&(out_obs==1)&&(out_etc==0)&&(out_tau==0)
%         next_xi=next_xi_obs;
%     elseif (out_con==0)&&(out_obs==0)&&(out_etc==1)&&(out_tau==0)
%         next_xi=next_xi_etc;
%     elseif (out_con==0)&&(out_obs==0)&&(out_etc==0)&&(out_tau==1)
%         next_xi=next_xi_tau;
%     elseif (out_con==1)&&(out_obs==1)&&(out_etc==0)&&(out_tau==0)
%         next_xi=next_xi_vec_co(:,I2);
%     elseif (out_con==1)&&(out_obs==0)&&(out_etc==1)&&(out_tau==0)
%         next_xi=next_xi_vec_ce(:,I2);
%     elseif (out_con==1)&&(out_obs==0)&&(out_etc==0)&&(out_tau==1)
%         next_xi=next_xi_vec_ct(:,I2);
%     elseif (out_con==0)&&(out_obs==1)&&(out_etc==1)&&(out_tau==0)
%         next_xi=next_xi_vec_oe(:,I2);
%     elseif (out_con==0)&&(out_obs==1)&&(out_etc==0)&&(out_tau==1)
%         next_xi=next_xi_vec_ot(:,I2);
%     elseif (out_con==0)&&(out_obs==0)&&(out_etc==1)&&(out_tau==1)
%         next_xi=next_xi_vec_et(:,I2); 
%     elseif (out_con==1)&&(out_obs==1)&&(out_etc==1)&&(out_tau==0)
%         next_xi=next_xi_vec_coe(:,I3);
%     elseif (out_con==1)&&(out_obs==1)&&(out_etc==0)&&(out_tau==1)
%         next_xi=next_xi_vec_cot(:,I3);
%     elseif (out_con==1)&&(out_obs==0)&&(out_etc==1)&&(out_tau==1)
%         next_xi=next_xi_vec_cet(:,I3);
%     elseif (out_con==0)&&(out_obs==1)&&(out_etc==1)&&(out_tau==1)
%         next_xi=next_xi_vec_oet(:,I3);
%     else
%         next_xi=next_xi_vec_coet(:,I4);
%     end
end

function out = C(xi)
global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con delta_etc tau_ub timer_max perturbation
    
    timer_aux=xi(25);

    xi=xi+perturbation.*sin(timer_aux).*[ones(22,1);0;0;0];
q=xi(1:4);
omega=xi(5:7);
h_con=xi(8);
hq=xi(9:12);
homega=xi(13:15);
qs=xi(16:19);
omegas=xi(20:22);
tau=xi(23);
timer=xi(24);
% V_con=xi(17);
% Vtest_con=xi(18);
% V_obs=xi(19);
% Vtest_obs=xi(20);

if (h_con.*qs'*[1;0;0;0])>=-delta_con%here use synthetic state
    out_con=1;
else
    out_con=0;
end

if (q'*hq)>=-delta_obs
    out_obs=1;
else
    out_obs=0;
end

% %difference between homega and omegas
%     diff_hq_qs=quatmultiply(quatconj(hq'),qs');
%     diff_hq_qs=norm(diff_hq_qs'-[1;0;0;0]);
%     diff_ho_os=norm(homega-omegas);
%     diff=diff_hq_qs+diff_ho_os;
%     if norm(homega-omegas)<=delta_etc
%         out_etc=1;
%     else
%         out_etc=0;
%     end
% 
%     if tau<=tau_ub
%         out_tau=1;
%     else
%         out_tau=0;
%     end
    if timer<=timer_max
        out_timer=1;
    else
        out_timer=0;
    end
    
out=out_con&out_obs&out_timer;
end

function out = D(xi)
global alpha_obs1 alpha_obs2 beta_con1 beta_con2 delta_obs delta_con delta_etc tau_ub timer_max perturbation
    
    timer_aux=xi(25);

    xi=xi+perturbation.*sin(timer_aux).*[ones(22,1);0;0;0];
q=xi(1:4);
omega=xi(5:7);
h_con=xi(8);
hq=xi(9:12);
homega=xi(13:15);
qs=xi(16:19);
omegas=xi(20:22);
tau=xi(23);
timer=xi(24);
% V_con=xi(17);
% Vtest_con=xi(18);
% V_obs=xi(19);
% Vtest_obs=xi(20);

if (h_con.*qs'*[1;0;0;0])<=-delta_con%here use synthetic state
    out_con=1;
else
    out_con=0;
end

if (q'*hq)<=-delta_obs
    out_obs=1;
else
    out_obs=0;
end

% %difference between homega and omegas
%     diff_hq_qs=quatmultiply(quatconj(hq'),qs');
%     diff_hq_qs=norm(diff_hq_qs'-[1;0;0;0]);
%     diff_ho_os=norm(homega-omegas);
%     diff=diff_hq_qs+diff_ho_os;
%     if norm(homega-omegas)>=delta_etc
%         out_etc=1;
%     else
%         out_etc=0;
%     end
%     
%     if tau>=tau_ub
%         out_tau=1;
%     else
%         out_tau=0;
%     end
    if timer>=timer_max
        out_timer=1;
    else
        out_timer=0;
    end

out=out_con|out_obs|out_timer;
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


% function [val,grad] = fcn_V_obs(x)
% global alpha_obs2
% q=x(1:4);
% omega=x(5:7);
% h_con=x(8);
% hq=x(9:12);
% homega=x(13:15);
% h_obs=x(16);
% 
% val=2/(2-alpha_obs2)*(2-2*h_obs.*q'*hq)^(1-alpha_obs2/2)+0.5.*(omega-homega)'*(omega-homega);
% aux=(2-2.*h_obs.*q'*hq)^(alpha_obs2/2);
% % if abs(p.*q'*hq-1)>=eps
% if h_obs.*q'*hq<1
%     grad=[-2.*h_obs.*hq./aux;omega-homega;-2.*h_obs.*q./aux;homega-omega;0];
% else
%     grad=[zeros(4,1);omega-homega;zeros(4,1);homega-omega;0];
% end
% end
% 
% function [val,grad] = fcn_V_con(x)
% global beta_con1
% q=x(1:4);
% omega=x(5:7);
% h_con=x(8);
% 
% val=2/(2-beta_con1)*(2-2*h_con*q(1))^(1-beta_con1/2)+0.5.*omega'*omega;
% aux=(2-2*h_con*q(1))^(beta_con1/2);
% % if abs(p.*q'*hq-1)>=eps
% if h_con*q(1)<1
%     grad=[-2.*h_con.*[1;0;0;0]./aux;omega;0];
% else
%     grad=[zeros(4,1);omega;0];
% end
% end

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