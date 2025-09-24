close all
clear all

% set(0,'defaulttextInterpreter','latex')

%%nom
load data_nom_wMBETC_FT t_nom_wMBETC_FT j_nom_wMBETC_FT xi_nom_wMBETC_FT outc2p_nom_wMBETC_FT outobs_nom_wMBETC_FT outs2c_nom_wMBETC_FT  
phi_norm=xi_nom_wMBETC_FT(:,1:20);
phi_norm=(sum(phi_norm.^2,2)).^(0.5);
phi_t=t_nom_wMBETC_FT;

t_phi_channel=phi_t(outs2c_nom_wMBETC_FT==1);%s2c channel events
t_phi_inter=t_phi_channel-[0;t_phi_channel(1:end-1)];

t_phi_Hc=phi_t(outc2p_nom_wMBETC_FT==1);%Hc events
t_phi_inter_Hc=t_phi_Hc-[0;t_phi_Hc(1:end-1)];

t_phi_Ho=phi_t(outobs_nom_wMBETC_FT==1);%Ho events
t_phi_inter_Ho=t_phi_Ho-[0;t_phi_Ho(1:end-1)];

load data_nom_wMBETC_AS t_nom_wMBETC_AS j_nom_wMBETC_AS xi_nom_wMBETC_AS outc2p_nom_wMBETC_AS outs2c_nom_wMBETC_AS  
phi_ast_norm=xi_nom_wMBETC_AS(:,1:16);
phi_ast_norm=(sum(phi_ast_norm.^2,2)).^(0.5);
phi_ast_t=t_nom_wMBETC_AS;

t_phi_ast_channel=phi_ast_t(outs2c_nom_wMBETC_AS==1);%s2c channel events
t_phi_ast_inter=t_phi_ast_channel-[0;t_phi_ast_channel(1:end-1)];

load data_nom_wMBwoETCwTC_FT t_nom_wMBwoETCwTC_FT j_nom_wMBwoETCwTC_FT xi_nom_wMBwoETCwTC_FT outc2p_nom_wMBwoETCwTC_FT outs2c_nom_wMBwoETCwTC_FT 
phi_dag_norm=xi_nom_wMBwoETCwTC_FT(:,1:20);
phi_dag_norm=(sum(phi_dag_norm.^2,2)).^(0.5);
phi_dag_t=t_nom_wMBwoETCwTC_FT;

t_phi_dag_channel=phi_dag_t(outs2c_nom_wMBwoETCwTC_FT==1);%s2c channel events
t_phi_dag_inter=t_phi_dag_channel-[0;t_phi_dag_channel(1:end-1)];

load data_nom_woMBwoETC_FT t_nom_woMBwoETC_FT j_nom_woMBwoETC_FT xi_nom_woMBwoETC_FT outc2p_nom_woMBwoETC_FT outobs_nom_woMBwoETC_FT 
phi_ddag_norm=xi_nom_woMBwoETC_FT(:,1:16);
phi_ddag_norm=(sum(phi_ddag_norm.^2,2)).^(0.5);
phi_ddag_t=t_nom_woMBwoETC_FT;

%%rob
load data_rob_wMBETC_FT t_rob_wMBETC_FT j_rob_wMBETC_FT xi_rob_wMBETC_FT outc2p_rob_wMBETC_FT outobs_rob_wMBETC_FT outs2c_rob_wMBETC_FT  
phi_rob_norm=xi_rob_wMBETC_FT(:,1:20);
phi_rob_norm=(sum(phi_rob_norm.^2,2)).^(0.5);
phi_rob_t=t_rob_wMBETC_FT;

t_phi_rob_channel=phi_rob_t(outs2c_rob_wMBETC_FT==1);%s2c channel events
t_phi_rob_inter=t_phi_rob_channel-[0;t_phi_rob_channel(1:end-1)];

t_phi_rob_Hc=phi_t(outc2p_rob_wMBETC_FT==1);%Hc events
t_phi_rob_inter_Hc=t_phi_rob_Hc-[0;t_phi_rob_Hc(1:end-1)];

t_phi_rob_Ho=phi_t(outobs_rob_wMBETC_FT==1);%Ho events
t_phi_rob_inter_Ho=t_phi_rob_Ho-[0;t_phi_rob_Ho(1:end-1)];

load data_rob_wMBETC_AS t_rob_wMBETC_AS j_rob_wMBETC_AS xi_rob_wMBETC_AS outc2p_rob_wMBETC_AS outs2c_rob_wMBETC_AS  
phi_rob_ast_norm=xi_rob_wMBETC_AS(:,1:16);
phi_rob_ast_norm=(sum(phi_rob_ast_norm.^2,2)).^(0.5);
phi_rob_ast_t=t_rob_wMBETC_AS;

t_phi_rob_ast_channel=phi_rob_ast_t(outs2c_rob_wMBETC_AS==1);%s2c channel events
t_phi_rob_ast_inter=t_phi_rob_ast_channel-[0;t_phi_rob_ast_channel(1:end-1)];

load data_rob_wMBwoETCwTC_FT t_rob_wMBwoETCwTC_FT j_rob_wMBwoETCwTC_FT xi_rob_wMBwoETCwTC_FT outc2p_rob_wMBwoETCwTC_FT outs2c_rob_wMBwoETCwTC_FT 
phi_rob_dag_norm=xi_rob_wMBwoETCwTC_FT(:,1:20);
phi_rob_dag_norm=(sum(phi_rob_dag_norm.^2,2)).^(0.5);
phi_rob_dag_t=t_rob_wMBwoETCwTC_FT;

t_phi_rob_dag_channel=phi_rob_dag_t(outs2c_rob_wMBwoETCwTC_FT==1);%s2c channel events
t_phi_rob_dag_inter=t_phi_rob_dag_channel-[0;t_phi_rob_dag_channel(1:end-1)];

load data_rob_woMBwoETC_FT t_rob_woMBwoETC_FT j_rob_woMBwoETC_FT xi_rob_woMBwoETC_FT outc2p_rob_woMBwoETC_FT outobs_rob_woMBwoETC_FT 
phi_rob_ddag_norm=xi_rob_woMBwoETC_FT(:,1:16);
phi_rob_ddag_norm=(sum(phi_rob_ddag_norm.^2,2)).^(0.5);
phi_rob_ddag_t=t_rob_woMBwoETC_FT;

% t_phi_ddag_channel=t(outs2c_nom_wMBETC_FT==1);%s2c channel events
% t_phi_ddag_inter=t_phi_ddag_channel-[0;t_phi_ddag_channel(1:end-1)];

%1 plot
% layout = [1;1;1;1]*ones(1,8);
% % h=create_axis(layout,15,...
% %     'innerymargin',0.015,...
% %     'botmargin',.13,...
% %     'innerxmargin',0.06,...
% %     'leftmargin',0.05);
% h=create_axis(layout,18,...
%     'innerymargin',0.018,...
%     'botmargin',0.15,...
%     'innerxmargin',0.015,...
%     'leftmargin',0.1);

%2 col plots
layout = [[1;2;3]*ones(1,4) [4;5;6]*ones(1,4)];
% h=create_axis(layout,15,...
%     'innerymargin',0.015,...
%     'botmargin',0.2,...
%     'innerxmargin',0.06,...
%     'leftmargin',0.05);
%2 col plots
layout = [[1;1;2;2;3;3]*ones(1,6) [4;4;5;5;6;6]*ones(1,6)];
% h=create_axis(layout,15,...
%     'innerymargin',0.015,...
%     'botmargin',0.2,...
%     'innerxmargin',0.06,...
%     'leftmargin',0.05);
h=create_axis(layout,25,...
    'innerymargin',0.05,...
    'botmargin',0.1,...
    'innerxmargin',0.055,...%'innerxmargin',0.025,...
    'leftmargin',0.2);

colors = get(gca,'colororder');
blue=colors(1,:);
red=colors(2,:);
yellow=colors(3,:);
purple=colors(4,:);
green=colors(5,:);
grey=[0.7 0.7 0.7];
lineWidth = 3*1.5;
markerSize = 5*1.5;

xlim = [0,100];

%=================================1
axes(h(1))
% plot(phi_t,phi_norm,'LineWidth',lineWidth,'LineStyle','-','Color',red);
plot(phi_ast_t,phi_ast_norm,'LineWidth',lineWidth,'LineStyle','-.','Color',green);hold on;
plot(phi_dag_t,phi_dag_norm,'LineWidth',lineWidth,'LineStyle',':','Color',blue);hold on;
plot(phi_ddag_t,phi_ddag_norm,'-','LineWidth',lineWidth,'Color',yellow);hold on;
plot(phi_t,phi_norm,'LineWidth',lineWidth,'LineStyle','--','Color',red);

% plot(t,norm_err_omega,'LineWidth',lineWidth,'LineStyle','-','Color',grey);hold on;
% plot(t,norm_err_omegas,'LineWidth',lineWidth,'LineStyle','-.','Color',green);hold on;
% plot(t,norm_err_omegao,'LineWidth',lineWidth,'LineStyle',':','Color',blue);hold on;
% plot(t_woETC,norm_err_omega_woETC,'--','LineWidth',lineWidth,'Color',yellow);hold on;
% plot(t_woETC,norm_err_omegao_woETC,'.--','LineWidth',lineWidth,'Color',red);
% % hold on;

% leg=legend({'$\norm[\Amc]{\phi^\ast}$','$\norm[\Amc]{\phi^\dag}$','$\norm[\Amc]{\phi^\ddag}$','$\norm[\Amc]{\phi}$'},'fontsize',8);
% legend('boxon')
% leg.Orientation='horizontal';
% set(leg,'NumColumns',1,...
%     'Location','southwest')
% pos = leg.Position;
% set(leg,...
%     'Position',pos+[-0.07 0 0 0])
% grid on

leg=legend({'(a)','(b)','(c)','\text{ours}'},'fontsize',12);
legend('boxoff')
leg.Orientation='vertical';
set(leg,'NumColumns',1,...
    'Location','southeast')
pos = leg.Position;
set(leg,...
    'Position',pos+[-0.4 -0.04 0 0.08])

ylim_ub=max(phi_norm);
ylim_ub=max(ylim_ub,max(phi_ast_norm));
ylim_ub=max(ylim_ub,max(phi_dag_norm));
ylim_ub=max(ylim_ub,max(phi_ddag_norm));

ylim_ub=3.905000538890365e+06;

ylim = [1e-10 ylim_ub];
ylim(2)=10.*ylim(2);

% ylim = enlarge(ylim,1.1);
% xticks = ([0 1 2 3 4 5 6 7 8 9 10]);
% xticklabels({'0','1','2','3','4','5','6','7','8','9','10'})
set(gca,'xlim',xlim,'ylim',ylim,'xticklabel','')

set(gca, 'YScale', 'log')
yticks([10^(-10) 10^(-2) 10^6]);
yticklabels({'10^{-10}','10^{-2}','10^{6}'})
% yticks = ([10^(-6) 10^(-3) 10^0 10^3 10^6]);
% yticklabels({'10^{-6}','10^{-3}','10^{0}','10^{3}','10^{6}'})
% xlabel('$t\,[s]$','fontsize',12)
ax = gca; % current axes
ax.FontSize = 12;
grid on
%=================================2

axes(h(2))
% plot(t_phi_channel,t_phi_inter,'o','color',red,'MarkerSize',markerSize,'LineWidth',0.2*lineWidth);hold on;%plot solid lines
plot(t_phi_ast_channel,t_phi_ast_inter,'^','color',green,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth);hold on;%plot solid lines
plot(t_phi_dag_channel,t_phi_dag_inter,'v','color',blue,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth);hold on;
plot(phi_ddag_t,100.*ones(size(phi_ddag_t)),'color',yellow,'LineStyle','-','LineWidth',lineWidth);hold on;%plot solid lines
plot(t_phi_channel,t_phi_inter,'o','color',red,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth);
grid on

leg=legend({'(a)','(b)','(c)','\text{ours}'},'fontsize',12);
legend('boxoff')
leg.Orientation='vertical';
set(leg,'NumColumns',1,...
    'Location','southeast')
pos = leg.Position;
set(leg,...
    'Position',pos+[-0.4 -0.04 0 0.08])


ylim = [0.01 100];

% set(gca,'xlim',xlim,'ylim',ylim)
set(gca,'xlim',xlim,'ylim',ylim,'xticklabel','')
% yticks = ([0 10 20]);
% yticklabels({'0','10','$+\infty$'})


% xticks([0 25 50 75 100]);
% xticklabels({'0','25','50','75','100'})

set(gca, 'YScale', 'log')
yticks([10^(-2) 1 100]);
yticklabels({'10^{-2}','10^{0}','+\infty'})
% yticks([10^(-2) 10^(-1) 1 10 100]);
% yticklabels({'10^{-2}','10^{-1}','10^{0}','10^1','+\infty'})
% xlabel('$t\,[s]$','fontsize',12)
ax = gca; % current axes
ax.FontSize = 12;
grid on

%=================================3

axes(h(3))
plot(t_phi_Hc,t_phi_inter_Hc,'<','color',red,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth);hold on
plot(t_phi_Ho,t_phi_inter_Ho,'>','color',red,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth);
grid on

leg=legend({'$\text{our } \mathcal{H}_c$','$\text{our } \mathcal{H}_o$'},'fontsize',12);
legend('boxoff')
leg.Orientation='vertical';
set(leg,'NumColumns',1,...
    'Location','southeast')
pos = leg.Position;
set(leg,...
    'Position',pos+[-0.335 0 0 0.08])


ylim = [0.1 10];

set(gca,'xlim',xlim,'ylim',ylim)

% yticks = ([0 10 20]);
% yticklabels({'0','10','$+\infty$'})


% xticks([0 20 40 60 80 100]);
% xticklabels({'0','20','40','60','80','100'})
xticks([0 25 50 75 100]);
xticklabels({'0','25','50','75','100'})

set(gca, 'YScale', 'log')
yticks([10^(-1) 1 10]);
yticklabels({'10^{-1}','10^{0}','10^1'})
xlabel('$t\,[s]$','fontsize',12)
ax = gca; % current axes
ax.FontSize = 12;
grid on



%=================================4
axes(h(4))
% plot(phi_rob_t,phi_rob_norm,'LineWidth',lineWidth,'LineStyle','-','Color',red);
plot(phi_rob_ast_t,phi_rob_ast_norm,'LineWidth',lineWidth,'LineStyle','-.','Color',green);hold on;
plot(phi_rob_dag_t,phi_rob_dag_norm,'LineWidth',lineWidth,'LineStyle',':','Color',blue);hold on;
plot(phi_rob_ddag_t,phi_rob_ddag_norm,'-','LineWidth',lineWidth,'Color',yellow);hold on;
plot(phi_rob_t,phi_rob_norm,'LineWidth',lineWidth,'LineStyle','--','Color',red);


% leg=legend({'(a)','(b)','(c)','\text{ours}'},'fontsize',12);
% legend('boxon')
% leg.Orientation='vertical';
% set(leg,'NumColumns',1,...
%     'Location','northeast')
% pos = leg.Position;
% set(leg,...
%     'Position',pos+[0.1 0 0 0])

ylim_ub=max(phi_rob_norm);
ylim_ub=max(ylim_ub,max(phi_rob_ast_norm));
ylim_ub=max(ylim_ub,max(phi_rob_dag_norm));
ylim_ub=max(ylim_ub,max(phi_rob_ddag_norm));


ylim_ub=3.905000538890365e+06;

ylim = [1e-10 ylim_ub];
ylim(2)=10.*ylim(2);

% ylim = enlarge(ylim,1.1);
% xticks = ([0 1 2 3 4 5 6 7 8 9 10]);
% xticklabels({'0','1','2','3','4','5','6','7','8','9','10'})
set(gca,'xlim',xlim,'ylim',ylim,'xticklabel','','yticklabel','')
yticks([10^(-10) 10^(-2) 10^6]);
yticklabels({'10^{-10}','10^{-2}','10^{6}'})
set(gca, 'YScale', 'log')
% ylim = enlarge(ylim,1.1);
% xticks = ([0 1 2 3 4 5 6 7 8 9 10]);
% xticklabels({'0','1','2','3','4','5','6','7','8','9','10'})
% set(gca,'xlim',xlim,'ylim',ylim,'xticklabel','')


% yticks([10^(-3) 10^0 10^3 10^6]);%%
% yticklabels({'10^{-3}','10^{0}','10^{3}','10^{6}'})
% yticks = ([10^(-6) 10^(-3) 10^0 10^3 10^6]);
% yticklabels({'10^{-6}','10^{-3}','10^{0}','10^{3}','10^{6}'})
% xlabel('$t\,[s]$','fontsize',12)

ax = gca; % current axes
ax.FontSize = 12;
grid on
%=================================5
axes(h(5))
% plot(t_phi_channel,t_phi_inter,'o','color',red,'MarkerSize',markerSize,'LineWidth',0.2*lineWidth);hold on;%plot solid lines
plot(t_phi_rob_ast_channel,t_phi_rob_ast_inter,'^','color',green,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth);hold on;%plot solid lines
plot(t_phi_rob_dag_channel,t_phi_rob_dag_inter,'v','color',blue,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth);hold on;
plot(phi_rob_ddag_t,100.*ones(size(phi_rob_ddag_t)),'color',yellow,'LineStyle','-','LineWidth',lineWidth);hold on;%plot solid lines
plot(t_phi_rob_channel,t_phi_rob_inter,'o','color',red,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth)
grid on

% leg=legend({'(a)','(b)','(c)','\text{ours}'},'fontsize',12);
% legend('boxon')
% leg.Orientation='vertical';
% set(leg,'NumColumns',2,...
%     'Location','southwest')
% pos = leg.Position;
% set(leg,...
%     'Position',pos+[0.05 -0.025 0 0])

ylim = [0.01 100];

set(gca,'xlim',xlim,'ylim',ylim,'xticklabel','','yticklabel','')

% yticks = ([0 10 20]);
% yticklabels({'0','10','$+\infty$'})


% xticks([0 20 40 60 80 100]);
% xticklabels({'0','20','40','60','80','100'})
% xticks([0 25 50 75 100]);
% xticklabels({'0','25','50','75','100'})

set(gca, 'YScale', 'log')
yticks([10^(-2) 1 100]);
yticklabels({'10^{-2}','10^{0}','+\infty'})
% yticks([10^(-2) 10^(-1) 1 10 100]);
% yticklabels({'10^{-2}','10^{-1}','10^{0}','10^1','+\infty'})
% yticks([10^(-2) 10^(-1) 1 10 100]);
% yticklabels({'10^{-2}','10^{-1}','10^{0}','10^1','+\infty'})
% xlabel('$t\,[s]$','fontsize',12)
ax = gca; % current axes
ax.FontSize = 12;
grid on

%=================================6

axes(h(6))
plot(t_phi_rob_Hc,t_phi_rob_inter_Hc,'<','color',red,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth);hold on
plot(t_phi_rob_Ho,t_phi_rob_inter_Ho,'>','color',red,'MarkerSize',markerSize,'LineWidth',0.3*lineWidth);
grid on

% leg=legend({'$\text{our } \mathcal{H}_c$','$\text{our } \mathcal{H}_o$'},'fontsize',12);
% legend('boxoff')
% leg.Orientation='vertical';
% set(leg,'NumColumns',1,...
%     'Location','southeast')
% pos = leg.Position;
% set(leg,...
%     'Position',pos+[-0.2 0 0 0])


ylim = [0.1 10];

set(gca,'xlim',xlim,'ylim',ylim)

% yticks = ([0 10 20]);
% yticklabels({'0','10','$+\infty$'})


% xticks([0 20 40 60 80 100]);
% xticklabels({'0','20','40','60','80','100'})
xticks([0 25 50 75 100]);
xticklabels({'0','25','50','75','100'})

set(gca, 'YScale', 'log')
yticks([10^(-1) 1 10]);
yticklabels({'10^{-1}','10^{0}','10^1'})
xlabel('$t\,[s]$','fontsize',12)
ax = gca; % current axes
ax.FontSize = 12;
grid on


matlabfrag2('app1')