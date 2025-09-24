%with synthetic model but xs updates upon time-triggered events rather than event-triggered events

% to remove round-off errors in expm(), enforce next_hx1=next_hx2=x (but non-imeplementable)

% function [td,jd,xid] = outputFeedback()
close all
clear all
rng('shuffle'); %reseed random number generator
global perturbation timer_max tau_max delta q_max A B H K L1 L2 dim_n dim_m dim_p epsilon G_para L_para ub_c lb_c%(Ad,Hd) observable; F1 and F2 are Hurwitz; eye(2)-expm(F2*delta)*expm(-F1*delta) is invertible
perturbation=1e-3;
tau_max = 5; %half of desired convergence instant
delta = 2; %SOD of ETM on sensor-controller channel
q_max = 2; %counter upper limit
timer_max=tau_max*q_max;%should transmit every timer_max seconds to make x_s equal hx

A=[1.2943, 0.0163 0.6935, -0.5260;...
-0.0740, 0.5459, -0.0217, 0.0868;...
0.0986, 0.4490, 0.4520, 0.4733;...
-0.0049, 0.4488, 0.1104, 0.8062]; %plant n*n
B=[0.0146, -0.1827;...
0.6413, 0.0038;...
0.3782, -0.3143;...
0.3777, -0.0320]; %n*m
H = [1, 0, -1, 1;...
0, 1, 0, 0];
%     E=2.*B;
%     Fmatrix=eye(2);

%     d = [1;1]; %constant disturbance m*1

dim_n = size(B,1);
dim_m = size(B,2);
dim_p = size(H,1);
%     Ad = [A E;zeros(dim_m,dim_n) zeros(dim_m,dim_m)];
%     Bd = [B;zeros(dim_m,dim_m)];
%     Hd = [H Fmatrix];
%         ObAH = obsv(A,H) 
%         unobAH = length(A)-rank(ObAH) % Number of unobservable states
%         CoAB = ctrb(A,B)
%         uncoAB = length(A) - rank(CoAB) % Number of uncontrollable states
%         ObAHd = obsv(Ad,Hd) 
%         unobAHd = length(Ad)-rank(ObAHd) % Number of unobservable states
%         CoABd = ctrb(Ad,Bd)
%         uncoABd = length(Ad) - rank(CoABd) % Number of uncontrollable states

% K=lqr(A,B,eye(dim_n),eye(dim_m))
K=[-0.3926, 0.6485, 0.2655, 7.2730;...
-12.2766, -0.0841, -4.2180, 4.2003];

epsilon=10;


% minEigQaux=norm(A-B*K)*norm(A-B*K);
% epsilon=25;
% alpha_aux=0.1;
% Qaux=(epsilon+alpha_aux+minEigQaux).*eye(dim_n);%some positive margin alpha_aux
% % icare()%compute the solution for the continuous-time algebraic Ricatti equation  
% [P,Kaux,EigAux] = icare(A-B*K,[],Qaux,[],[],[],[]);
% % P*(A-B*K)+transpose((A-B*K))*P+Qaux;%should equal 0
% G_para=alpha_aux + 1/epsilon*norm(P*B*K)*norm(P*B*K);
% L_para=norm(B*K);

[L_para,G_para]=cvx_paras(epsilon);

ub_c=10;
lb_c=0.1;

%     L1 = transpose(lqr(A',H',eye(dim_n),eye(dim_p))); %1st Luenberger: real eig(Ad-L1d*Hd)=-1.018 and -1.018 and -0.623
%     L2 = transpose(lqr(A',H',2*eye(dim_n),eye(dim_p))); %2nd Luenberger: real eig(Ad-L2d*Hd)=-1.395 and -1.395 and -0.768
L1=[7.007468939669478,-2.374061026858886;...
    0.471384689616262,3.210362279129848;...
    21.331985038497700,39.771317543437630;...
    19.516634167843150,42.616763259912600];
L2=[8.416825966054418,-3.208968158890317;...
    0.431132103954650,3.613230420813226;...
    24.929546871059400,47.538673566517275;...
    22.408874567629070,51.178773829362235];
%     F = A - L*H;
%     F2 = A - L2*H;

%eigs(A-L1*H) are not always negative, since we use pseudo-inverse
% F1=-eye(4);
% F2=-2.*eye(4);
% L1=(A-F1)*H'*(H*H')^(-1);
% L2=(A-F2)*H'*(H*H')^(-1);%okay since rank(H)=2=rowrank(H)
% eigs(A-L1*H)
% eigs(A-L2*H)

%         eigs(F1) %Re(F1)<0
%         eigs(F2) %Re(F2)<0

%     inv_H1 = eye(dim_n)-expm(F1*tau_max)*expm(-F2*tau_max);
%     inv_H2 = eye(dim_n)-expm(F2*tau_max)*expm(-F1*tau_max);
    %the problem is that expm use Taylor expansion for approximation thus
    %has some round-off errors, leading to imperfect matching from xs to hx1
%     trace(eye(dim_n)-inv_H1^(-1)-inv_H2^(-1));
    
%     H1 = (eye(dim_n)-expm(F1*tau_max)*expm(-F2*tau_max))^(-1);
%     H2 = eye(dim_n)-H1;

    TSPAN = [0 100];
    JSPAN = [0 20000];
    rule  = 1;
    x_0 = [5;-5;-5;5];
    chi_0= zeros(4,1);%sampled state from controller to actuator
    hx1_0 = zeros(4,1); 
    hx2_0 = zeros(4,1);
    xs_0 = zeros(4,1);%synthetic state
    tau_0 = 0;
    timer_0 = 0;
%     q_0 = 1;
    eta_0 = ub_c;
    timer_aux_0=0;
    xi_0 = [x_0;chi_0;hx1_0;hx2_0;xs_0;tau_0;timer_0;eta_0;timer_aux_0];
    options = odeset('AbsTol',1e-9,'RelTol',1e-9,'InitialStep',eps,'MaxStep',1e-3);
    
%     [t,j,xi] = HyEQsolver(@F,@G,@C,@D,xi_0,TSPAN,JSPAN,rule,options,'ode113');
    [t,j,xi] = HyEQsolver(@F,@G,@C,@D,xi_0,TSPAN,JSPAN,rule,options,'ode45');
    
x=xi(:,1:4);x_norm=(sum(x.^2,2)).^(0.5);
chi=xi(:,5:8);chi_norm=(sum(x.^2,2)).^(0.5);
hx1=xi(:,9:12);hx1_norm=(sum(x.^2,2)).^(0.5);
hx2=xi(:,13:16);hx2_norm=(sum(x.^2,2)).^(0.5);
xs=xi(:,17:20);xs_norm=(sum(x.^2,2)).^(0.5);
tau=xi(:,21);
% q=xi(:,18);
timer=xi(:,22);
eta=xi(:,23);

tx1_norm=(sum((x-hx1).^2,2)).^(0.5);
tx2_norm=(sum((x-hx2).^2,2)).^(0.5);
txshx_norm=(sum((xs-hx1).^2,2)).^(0.5);
txschi_norm=(sum((xs-chi).^2,2)).^(0.5);

% GR=max(eigs(A))%growth rate of the error |xs-\widehat{x}_1|
% %%choose two points in the log plot, x-axis separated by 10, say 40 50
% index1=find(abs(t-40)<=1e-5);
% index2=find(abs(t-50)<=1e-5);
% SLOPE=0.1*(log(txs1_norm(index2))-log(txs1_norm(index1)))%should match GR

    figure(1)
    subplot(4,1,1)
    plot(t,tx1_norm);legend('|x-\widehat{x}_1|');set(gca, 'YScale', 'log')
    subplot(4,1,2)
    plot(t,tx2_norm);legend('|x-\widehat{x}_2|');set(gca, 'YScale', 'log')
    subplot(4,1,3)
    plot(t,txshx_norm);legend('|xs-\widehat{x}_1|');set(gca, 'YScale', 'log')
    subplot(4,1,4)
    plot(t,txschi_norm);legend('|xs-chi|');set(gca, 'YScale', 'log')
    
    figure(2)
    subplot(3,2,1)
    plot(t,x_norm);legend('|x|');set(gca, 'YScale', 'log')
    subplot(3,2,2)
    plot(t,chi_norm);legend('|\chi|');set(gca, 'YScale', 'log')
    subplot(3,2,3)
    plot(t,hx1_norm);legend('|\widehat{x}_1|');set(gca, 'YScale', 'log')
    subplot(3,2,4)
    plot(t,hx2_norm);legend('|\widehat{x}_2|');set(gca, 'YScale', 'log')
    subplot(3,2,5)
    plot(t,xs_norm);legend('|x_s|');set(gca, 'YScale', 'log')
%     subplot(2,3,1) %1st component of: state, obs1, obs2, pr
%     plot(t,[xi(:,1) xi(:,dim_n+dim_m+1) xi(:,2*dim_n+2*dim_m+1) xi(:,3*dim_n+3*dim_m+1)])
%     legend('x_1','hx1_1','hx2_1','x_s1')
%     subplot(2,3,2) %2nd component of: state, obs1, obs2, pr
%     plot(t,[xi(:,2) xi(:,dim_n+dim_m+2) xi(:,2*dim_n+2*dim_m+2) xi(:,3*dim_n+3*dim_m+2)])
%     legend('x_2','hx1_2','hx2_2','x_s2')
%     subplot(2,3,3) %3rd component of: state, obs1, obs2, pr
%     plot(t,[xi(:,3) xi(:,dim_n+dim_m+3) xi(:,2*dim_n+2*dim_m+3) xi(:,3*dim_n+3*dim_m+3)])
%     legend('x_3','hx1_3','hx2_3','x_s3')
%     subplot(2,3,4) %4th component of: state, obs1, obs2, pr
%     plot(t,[xi(:,4) xi(:,dim_n+dim_m+4) xi(:,2*dim_n+2*dim_m+4) xi(:,3*dim_n+3*dim_m+4)])
%     legend('x_4','hx1_4','hx2_4','x_s4')
%     subplot(2,3,5) %disturbance 1st component: real, obs1, obs2, pr
%     plot(t,[xi(:,5) xi(:,dim_n+dim_m+5) xi(:,2*dim_n+2*dim_m+5) xi(:,3*dim_n+3*dim_m+5)])
%     legend('d_1','hd1_1','hd2_1','d_c_1')
%     subplot(2,3,6) %disturbance 1st component: real, obs1, obs2, pr
%     plot(t,[xi(:,6) xi(:,dim_n+dim_m+6) xi(:,2*dim_n+2*dim_m+6) xi(:,3*dim_n+3*dim_m+6)])
%     legend('d_2','hd1_2','hd2_2','d_c_2')
    
    figure(3)
    out1 = zeros(size(t));
    out2 = zeros(size(t));
    out3 = zeros(size(t));
    

    for i=1:1:length(t)
        out1(i) = controller.D(eta(i)); %controller event
        out2(i) = sensor.D(tau(i));%observer event
%         out2(i) = ETM.D(transpose(hx(i,:)),transpose(xs(i,:))); %channel event by SOD
        out3(i) = PETM.D(timer(i)); %channel event by periodicity
    end
    outc2p = out1;%controller-to-plant channel event
    outobs = out2;%observer event
    outs2c = out3; %sensor-to-controller channel event
    subplot(3,1,1)
    plot(t,outc2p)
    legend('c2p channel events')
    subplot(3,1,2)
    plot(t,outobs)
    legend('observer events')
    subplot(3,1,3)
    plot(t,outs2c)
    legend('s2c channel events')

%     figure(3)
%     subplot(3,1,1)
%     plot(t,out1)
%     legend('G1')
%     subplot(3,1,2)
%     plot(t,out2)
%     legend('G2')
%     subplot(3,1,3)
%     plot(t,out3)
%     legend('G3')

    t_rob_wMBwoETCwTC_FT=t;
    j_rob_wMBwoETCwTC_FT=j;
    xi_rob_wMBwoETCwTC_FT=xi;
    outc2p_rob_wMBwoETCwTC_FT=outc2p;
    outs2c_rob_wMBwoETCwTC_FT=outs2c;
    
    save data_rob_wMBwoETCwTC_FT t_rob_wMBwoETCwTC_FT j_rob_wMBwoETCwTC_FT xi_rob_wMBwoETCwTC_FT outc2p_rob_wMBwoETCwTC_FT outs2c_rob_wMBwoETCwTC_FT 

function dxi = F(xi)
global G_para L_para perturbation
timer_aux=xi(24);
xi=xi+perturbation.*sin(timer_aux).*[ones(20,1);0;0;0;0];

    x=xi(1:4);
    chi=xi(5:8);
    hx1=xi(9:12);
    hx2=xi(13:16);
    xs=xi(17:20);
    tau=xi(21);
    timer=xi(22);
    eta=xi(23);
   
    u = controller.output(chi); %use the chi (controller state) rather than the predictor state
%     u = 0; %null
    dx = plant.dynamics(x,u);
    dchi = controller.dynamics_flow(chi);
    y = plant.output(x);
    [dhx1,dhx2] = sensor.dynamics_flow(hx1,hx2,y,u);
    dxs = predictor.dynamics_flow(xs,u);
    dtau = 1;
%     dq = 0;
    dtimer = 1;
    deta = -2*L_para*eta - G_para - eta*eta;
    dtimer_aux=1;
    
    dxi = [dx;dchi;dhx1;dhx2;dxs;dtau;dtimer;deta;dtimer_aux];
    
    dxi=dxi+perturbation.*sin(timer_aux).*[ones(20,1);0;0;0;0];
end

function next_xi = G(xi)
global ub_c perturbation
timer_aux=xi(24);
xi=xi+perturbation.*sin(timer_aux).*[ones(20,1);0;0;0;0];

    x=xi(1:4);
    chi=xi(5:8);
    hx1=xi(9:12);
    hx2=xi(13:16);
    xs=xi(17:20);
    tau=xi(21);
    timer=xi(22);
    eta=xi(23);
    
    out1 = controller.D(eta); %controller event
    out2 = sensor.D(tau); %observer event
%     out2 = ETM.D(hx,xs); %channel event by SOD
    out3 = PETM.D(timer);     %channel event by periodic timer
    
    %the nominal controller has next_chi=x, but what is available now is
    %x_s, therefore, next_chi=x_s
    next_chi = controller.dynamics_jump(xs);%xs
%     [next_hx1,next_hx2] = sensor.dynamics_jump(hx1,hx2); %H1\xo[1]+H2\xo[2]
    [next_hx1,next_hx2] = sensor.dynamics_jump(x); %focing to be x (avoid round-off errors)
%     next_hx1=next_hx1+perturbation;
%     next_hx2=next_hx2+perturbation;
    
    next_xs = predictor.dynamics_jump(hx1); %\xo
    next_tau=0;
    next_timer=0;
%     next_q = sensor_ETM.dynamics_jump(q); %mod(q,q_max)+1
    next_eta = ub_c;
    
    G1_xi = [x;next_chi;hx1;hx2;          xs;     tau;     timer;     next_eta];
    G2_xi = [x;chi;     next_hx1;next_hx2;xs;     next_tau;timer;eta];%no SOD so no updating xs
%     G2_xi = [x;chi;     hx;next_xs;timer;     eta];      %update xs not timer
    G3_xi = [x;chi;     hx1;hx2;          next_xs;tau;     next_timer;eta];%update xs and timer
    
    %randomly choosing one jump
    jump_choices=[out1 out2 out3];
    next_X_choices=[G1_xi G2_xi G3_xi];

    jump_active=find(jump_choices==1);%indices of active jumps
    No_jump_active=length(jump_active);%number of active jumps
    I=round(1+(No_jump_active-1)*rand(1,1));%a random number in {1,2,..., No_jump_active}
    next_X_choices_active=next_X_choices(:,jump_active);%active jump maps
    next_xi=next_X_choices_active(:,I);

    next_xi=[next_xi;timer_aux]+perturbation.*sin(timer_aux).*[ones(20,1);0;0;0;0];
end

function out = C(xi)
global perturbation
timer_aux=xi(24);
xi=xi+perturbation.*sin(timer_aux).*[ones(20,1);0;0;0;0];
    x=xi(1:4);
    chi=xi(5:8);
    hx1=xi(9:12);
    hx2=xi(13:16);
    xs=xi(17:20);
    tau=xi(21);
    timer=xi(22);
    eta=xi(23);
    
    out1 = controller.C(eta); %controller event
    out2 = sensor.C(tau); %observer event
%     out2 = ETM.D(hx,xs); %channel event by SOD
    out3 = PETM.C(timer);     %channel event by periodic timer
    
    out = out1 & out2 & out3;
end

function out = D(xi)
global perturbation
timer_aux=xi(24);
xi=xi+perturbation.*sin(timer_aux).*[ones(20,1);0;0;0;0];
    x=xi(1:4);
    chi=xi(5:8);
    hx1=xi(9:12);
    hx2=xi(13:16);
    xs=xi(17:20);
    tau=xi(21);
    timer=xi(22);
    eta=xi(23);
    
    out1 = controller.D(eta); %controller event
    out2 = sensor.D(tau); %observer event
%     out2 = ETM.D(hx,xs); %channel event by SOD
    out3 = PETM.D(timer);     %channel event by periodic timer
    
    out = out1 | out2 | out3;
end