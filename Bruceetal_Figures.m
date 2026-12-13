%% ------------------------------------------------------------------------ 
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
%  
%  Figure 1, 2 B-C, 3, 4
%
%  Code Copyright (2026): Nicole Bruce and Amber M. Smith
%  Last updated: 13 December 2026
% -------------------------------------------------------------------------

clear all;
close all;
warning off;


%% Read in data for Cohort 1
C1dat = xlsread('Cohort1Data', 1, 'A2:J97');
id = unique(C1dat(:,1));
numVolunteers = length(id);    
numDays = 8; 

Vdat = zeros(numVolunteers, numDays);
Edat = zeros(numVolunteers, numDays);
Mdat = zeros(numVolunteers, numDays);

for i = 1:numVolunteers
    volunteer_id = id(i);
    idx = C1dat(:,1) == volunteer_id;
    day_values = C1dat(idx, 2:6);  % Columns: [Day, V, E, S, M]

    % Assign V values to the correct columns
    for j = 1:size(day_values,1)
        day = day_values(j,1);
        V = day_values(j,2);
        if V==0
             logVdat(i, day+1) = 0;  % +1 because MATLAB indices start at 1
             Vdat(i,day+1)=V;
        else
        logVdat(i, day+1) = log10(V);  % +1 because MATLAB indices start at 1
        Vdat(i,day+1)=V;
        end
        E = day_values(j,3);
        Edat(i, day+1) = E;  % +1 because MATLAB indices start at 1

        M = day_values(j,4);
        Mdat(i, day+1) = M;  % +1 because MATLAB indices start at 1

        S = day_values(j,5);
        Sdat(i, day+1) = S;  % +1 because MATLAB indices start at 1
    end
end

%% Read in parameters
% Full model best fit parameters
bestparams = xlsread('Supplemental Data 1', 'Sheet1', 'B3:Y15');


%% Plotting parameters
tmax = 7;
tscat = [0,1:tmax];

lightGrey   = [0.75 0.75 0.75];

baselinefont = 12;

patient_colors = containers.Map('KeyType','double','ValueType','any');
patient_colors(103) = [0.5, 0.5, 0.5]; %gray
patient_colors(107) = [0.5, 0, 0.5]; %purple
patient_colors(110) = [1, 0, 1]; %magenta
patient_colors(111) = [1, 0, 0]; %red
patient_colors(112) = [0.85, 0.65, 0.13]; %goldenrod
patient_colors(204) = [1, 0.55, 0]; % darkorange
patient_colors(207) = [0.55, 0.27, 0.07]; % saddlebrown
patient_colors(302) = [0, 0, 0.8]; % mediumblue 
patient_colors(307) = [0.12, 0.56, 1]; % dodgerblue
patient_colors(308) = [0.25, 0.88, 0.82]; % turquoise
patient_colors(311) = [0, 0.39, 0]; % darkgreen
patient_colors(312) = [0.49, 0.99, 0]; % lawngreen

%Create color matrix
color = zeros(numel(id),3);
    for n = 1:numel(id)
        color(n,:) = patient_colors(id(n));
    end

%% Figure 1 A
figure;xSize = 16; ySize = 3;
set(gcf,'Position',[0 700 xSize*50 ySize*55]);

% Plot virus
subplot(1,3,1);
hold on;
for i = 1:12
    plot(tscat,logVdat(i,:),'^-','Color',lightGrey,'Markerfacecolor','w','Markersize',8,'LineWidth',1); 
end
plot(tscat,mean(logVdat,"omitnan"),'k^-','Markerfacecolor','k','Markersize',10,'LineWidth',2); 
xlabel('Time (day)');ylabel({'Virus';'(log_{10} copies/ml)'});
set(gca,'Xlim',[-0.25 8], 'Ylim',[-1.5 8],'FontName','arial','FontSize',baselinefont);
box on
hold off;

% Plot CD8+ effector T cells
subplot(1,3,2);
hold on;
for i = 1:12
plot(tscat,log10(Edat(i,:)),'o-','Color',lightGrey,'Markerfacecolor','w','Markersize',8,'LineWidth',1); 
end
plot(tscat,mean(log10(Edat),"omitnan"),'ko-','Markerfacecolor','k','Markersize',10,'LineWidth',2); 
xlabel('Time (day)');ylabel({'Log_{10} Effecor';'CD8^+ T-cells'});
set(gca,'Xlim',[-0.5 8], 'Ylim',[4 8],'FontName','arial','FontSize',baselinefont); 
box on
hold off;

% Plot CD8+ memory T cells
subplot(1,3,3);
hold on;
for i = 1:12
plot(tscat,log10(Mdat(i,:)),'s-','Color',lightGrey,'Markerfacecolor','w','Markersize',8,'LineWidth',1); 
end
plot(tscat,mean(log10(Mdat),"omitnan"),'ks-','Markerfacecolor','k','Markersize',10,'LineWidth',2); 
xlabel('Time (day)');ylabel({'Log_{10} Memory';'CD8^+ T cells'});
set(gca,'Xlim',[-0.5 8], 'Ylim',[5 8],'FontName','arial','FontSize',baselinefont); 
box on
hold off;

%% Figure 1 B
% Create table for baseline values
baseline = table(id,Edat(:,1), Mdat(:,1), 'VariableNames', {'id','E0', 'M0'});

figure;xSize = 8; ySize = 3;
set(gcf,'Position',[900 700 xSize*50 ySize*60]);
% Plot CD8+ effector T cell baseline
subplot(1,2,1)
config = struct();
config.E0.log    = true;
config.E0.label  = {'Baseline Effector'; 'CD8^+ T cells (log_{10})'};
config.E0.xlim    = [3.9 6.5];
config.E0.ticks = [4,5,6];
plot_violin(baseline, 'E0', color,config,0.5,baselinefont)
% Plot CD8+ memory T cell baseline
subplot(1,2,2)
config.M0.log    = true;
config.M0.label  = {'Baseline Memory'; 'CD8^+ T cells (log_{10})'};
config.M0.xlim    = [5.1 7.6];
config.M0.ticks = [6,7];
plot_violin(baseline, 'M0', color,config,0.5,baselinefont)

%% Figure 1 C-D

% Find day of infection resolution
InfectionRes = zeros(12,1);
for i = 1:12
    days = linspace(0,7,8);
    V= Vdat(i,:);
    posIdx = find(V > 0, 1);

    firstPosDay = days(posIdx);

    % Now search *after* the first positive for a zero
    afterV = V(posIdx+1:end);
    afterDays = days(posIdx+1:end);

    clearIdx = find(afterV == 0, 1);

    if isempty(clearIdx)
        % No clearance
        InfectionRes(i) = NaN;
    else
        InfectionRes(i) = afterDays(clearIdx);
    end
end

% Find virus exposure
VirusExposure = zeros(12,1);
for i = 1:12
    V= Vdat(i,:);
    valid = ~isnan(V);
    V = V(valid);
    caucV = cumtrapz(V);
    VirusExposure(i)=caucV(end);
end   

% Find AUC Effector T cells
AUCE = zeros(12,1);
for i = 1:12
    E= Edat(i,:);
    valid = ~isnan(E);
    E = E(valid);
    caucE = cumtrapz(E);
    AUCE(i)=caucE(end);
end   

% Find AUC Memory T cells
AUCM = zeros(12,1);
for i = 1:12
    M= Mdat(i,:);
    valid = ~isnan(M);
    M = M -  Mdat(i,1);
    M = M(valid);
    caucM = cumtrapz(M);
    AUCM(i)=caucM(end);
end   

% Create table of summary statistics
sumstats = table(id,Edat(:,1), Mdat(:,1),max(Vdat, [], 2),InfectionRes,VirusExposure,max(Edat, [],2),max(Mdat, [],2),AUCE,AUCM, 'VariableNames', {'id','E0', 'M0','PeakV','InfectionRes','VirusExposure','PeakE','PeakM','AUCE','AUCM'});

% Plot Fig 1 C
figure; xSize = 8; ySize = 10;
set(gcf,'Position',[0 0 xSize*50 ySize*60]);

subplot(3,2,1)
config.E0.log    = true;
config.E0.label  = {'Baseline Effector'; 'CD8^+ T cells (log_{10})'};
config.E0.xlim    = [4 6.7];
config.E0.ticks = [4.0,5.0,6.0];
config.PeakV.log    = true;
config.PeakV.label  = {'Peak Virus'; 'log_{10} copies/ml'};
config.PeakV.xlim    = [5 7.5];
config.PeakV.ticks = [5.0,5.5,6.0,6.5,7.0,7.5];
plot_correlations(sumstats,'E0','PeakV',patient_colors,config,baselinefont)

subplot(3,2,2)
config.VirusExposure.log    = true;
config.VirusExposure.label  = {'Virus Exposure'; 'log_{10} AUC'};
config.VirusExposure.xlim    = [4 8];
config.VirusExposure.ticks = [4,5,6,7,8];
plot_correlations(sumstats,'E0','VirusExposure',patient_colors,config,baselinefont)

subplot(3,2,3)
config.InfectionRes.log    = false;
config.InfectionRes.label  = {'Day of Infection'; 'Resolution'};
config.InfectionRes.xlim    = [3 8];
config.InfectionRes.ticks = [3,4,5,6,7,8];
plot_correlations(sumstats,'E0','InfectionRes',patient_colors,config,baselinefont)

subplot(3,2,4)
config.M0.log    = true;
config.M0.label  = {'Baseline Memory'; 'CD8^+ T cells (log_{10})'};
config.M0.xlim    = [5.5 7.5];
config.M0.ticks = [5.5,6.0,6.5,7.0,7.5];
plot_correlations(sumstats,'E0','M0',patient_colors,config,baselinefont)

subplot(3,2,5)
config.PeakE.log    = true;
config.PeakE.label  = {'Peak Effector'; 'CD8^+ T cells (log_{10})'};
config.PeakE.xlim    = [5 8];
config.PeakE.ticks = [5,6,7,8];
plot_correlations(sumstats,'E0','PeakE',patient_colors,config,baselinefont)

subplot(3,2,6)
config.PeakM.log    = true;
config.PeakM.label  = {'Peak Memory'; 'CD8^+ T cells (log_{10})'};
config.PeakM.xlim    = [6 8];
config.PeakM.ticks = [6.0,6.5,7.0,7.5,8.0];
plot_correlations(sumstats,'M0','PeakM',patient_colors,config,baselinefont)

% 
%% Figure 1 E-G
% Impute NaNs
for i = 1:size(logVdat,1)
    imputedVdat(i,:) = fillmissing(logVdat(i,:), 'linear');
end

for i = 1:size(Edat,1)
    imputedEdat(i,:) = fillmissing(log10(Edat(i,:)), 'linear', 'EndValues','none');
    imputedEdat(i,:) = fillmissing(imputedEdat(i,:), 'previous');
end

% Perform hierarchical clustering for virus
VirusClustering = linkage(imputedVdat,'ward');
% Set optimal cluster number for virus
Vk=3;
Virusclusters = cluster(VirusClustering, Vk);
% Plot virus clustering
figure; xSize = 17; ySize = 9;
set(gcf,'Position',[600 0 xSize*50 ySize*60]);
for cluster_id = 1:Vk
    idx = Virusclusters == cluster_id;
    subplot(3,4,cluster_id); hold on;
    data = imputedVdat(idx,:);
    ids = find(idx);
    for i = 1:length(ids)
    plot(tscat, data(i,:), 'LineWidth', 2, 'Color',color(ids(i),:));
    end
    plot(tscat, mean(data,1), 'k--', 'LineWidth', 3);
    ylabel({'Virus'; '(log_{10} copies/ml)'});
    xlabel('Time (day)');
    ylim([-0.25,8])
    xlim([-0.25,8])
    set(gca, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1,'FontName','arial','FontSize',baselinefont);
end

% Perform hierarchical clustering for T cells
TcellClustering = linkage(imputedEdat,'ward');
% Set optimal cluster number for T cells
Tk = 4;
Tcellclusters = cluster(TcellClustering, Tk);
% Plot T cell clustering
for cluster_id = 1:Tk
    idx = Tcellclusters == cluster_id;
    subplot(3,4,4+cluster_id); hold on;
    data = imputedEdat(idx,:);
    time = 0:7;
    ids = find(idx);
    for i = 1:length(ids)
    plot(time, data(i,:), 'LineWidth', 2, 'Color',color(ids(i),:));
    end
    plot(time, mean(data,1), 'k--', 'LineWidth', 3);
    ylabel({'Log_{10} Effector'; 'CD8^+ T cells'});
    xlabel('Time (day)');
    ylim([4,8])
    xlim([-0.25,8])
    set(gca, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1,'FontName','arial','FontSize',baselinefont);
end

% Combine virus and T cell data and standard scale
Pdat = [imputedVdat,imputedEdat];
Paired_scaled = zscore(Pdat, 0, 1);
% Perform hierarchical clustering on paired data
PairedClustering = linkage(Paired_scaled,'ward');
% Set optimal cluster number for paired data
Pk = 2;
Pairedclusters = cluster(PairedClustering, Pk);
% Plot paired clustering
for cluster_id = 1:Pk
    idx = Pairedclusters == cluster_id;
    data = Pdat(idx,:);
    time = 0:7;
    ids = find(idx);
    subplot(3,4,8+cluster_id*2-1); hold on;
    for i = 1:length(ids)
    plot(time, data(i,1:8), 'LineWidth', 2, 'Color',color(ids(i),:));
    end
    plot(time, mean(data(:,1:8),1), 'k--', 'LineWidth', 3);
    ylabel({'Virus'; '(log_{10} copies/ml)'});
    xlabel('Time (day)');
    ylim([-0.25,8])
    xlim([-0.25,8])
    set(gca, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1,'FontName','arial','FontSize',baselinefont);
    subplot(3,4,8+cluster_id*2); hold on;
    for i = 1:length(ids)
    plot(time, data(i,9:end), 'LineWidth', 2, 'Color',color(ids(i),:));
    end
    plot(time, mean(data(:,9:end),1), 'k--', 'LineWidth', 3);
    ylabel({'Log_{10} Effector'; 'CD8^+ T cells'});
    ylim([4,8])
    xlim([-0.25,8])
    xlabel('Time (day)');
    set(gca, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1,'FontName','arial','FontSize',baselinefont);
end

%% Figure 2 B
% Read in confidence intervals
Vminmax = dlmread('Vminmax.txt');
Eminmax = dlmread('Eminmax.txt');
Mminmax = dlmread('Mminmax.txt');

% Get confidence intervals for population
Vmax = Vminmax(1,:);
Vmin = Vminmax(2,:);
Emax = Eminmax(1,:);
Emin = Eminmax(2,:);
Mmax = Mminmax(1,:);
Mmin = Mminmax(2,:);

% Run best fit parameters for population
sol = dde23( @DDE_I1, bestparams(13,22), [bestparams(13,4) 75 0 0 0 bestparams(13,3) 0 0 0 zeros(1,bestparams(13,14))], [0 12.5], [], bestparams(13,:));
tspan = 0:0.01:10; 
Ys = deval(sol, tspan)';
Vbest = log10(Ys(:,4));
for i = 1:length(Vbest)
    if Vbest(i)<0
        Vbest(i) = 0; 
    end
end
Ebest = Ys(:,5)+bestparams(13,end-1);
Mbest = Ys(:,9)+bestparams(13,end);

% Plot population figure
figure;xSize = 4; ySize = 10;
set(gcf,'Position',[0 0 xSize*50 ySize*55]);
subplot(3,1,1)
fill([tspan fliplr(tspan)], [Vmin fliplr(Vmax)], [0.8  0.8  0.8],'EdgeColor','none'); hold on;
errorbar(tscat,mean(logVdat,"omitnan"),std(logVdat,"omitnan"),'k^','MarkerSize',10,'MarkerFaceColor','k','LineWidth',1);
plot(tspan, Vbest, 'k', 'LineWidth', 2);
xlabel('Time (days)');ylabel('Log_{10} Virus');
set(gca,'XLim',[-0.25 8+0.5],'XTick',0:2:8,'YLim',[-0.25 8],'YTick',0:2:8,'FontName','arial','FontSize',baselinefont);
hold off;
subplot(3,1,2)
fill([tspan fliplr(tspan)], [Emin fliplr(Emax)], [0.8  0.8  0.8],'EdgeColor','none'); hold on;
errorbar(tscat,mean(log10(Edat),"omitnan"),std(log10(Edat),"omitnan"),'ko','MarkerSize',10,'MarkerFaceColor','k','LineWidth',1);
plot(tspan, log10(Ebest), 'k', 'LineWidth', 2);
xlabel('Time (days)');ylabel('Log_{10} CD8^+ T cells');
set(gca,'XLim',[-0.25 8+0.5],'XTick',0:2:8,'YLim',[4 7.25],'YTick',4:1:7,'FontName','arial','FontSize',baselinefont);
hold off;
subplot(3,1,3)
fill([tspan fliplr(tspan)], [Mmin fliplr(Mmax)], [0.8  0.8  0.8],'EdgeColor','none'); hold on;
errorbar(tscat,mean(log10(Mdat),"omitnan"),std(log10(Mdat),"omitnan"),'ks','MarkerSize',10,'MarkerFaceColor','k','LineWidth',1);
plot(tspan, log10(Mbest), 'k', 'LineWidth', 2);
xlabel('Time (days)');ylabel('Log_{10} CD8^+ T cells');
set(gca,'XLim',[-0.25 8+0.5],'XTick',0:2:8,'YLim',[5.5 8],'YTick',4:1:8,'FontName','arial','FontSize',baselinefont);
hold off;

%% Figure 2 C
% Plot individual model fits
figure;xSize = 25; ySize = 8;
    set(gcf,'Position',[400 0 xSize*50 ySize*55]);
for i =1:12

    % Get confidence intervals for individual i
    Vmax = Vminmax(2*i+1,:);
    Vmin = Vminmax(2*i+2,:);
    Emax = Eminmax(2*i+1,:);
    Emin = Eminmax(2*i+2,:);
    Mmax = Mminmax(2*i+1,:);
    Mmin = Mminmax(2*i+2,:);

    % Run best fit parameters for individual i
    sol = dde23( @DDE_I1, bestparams(i,22), [bestparams(i,4) 75 0 0 0 bestparams(i,3) 0 0 0 zeros(1,bestparams(i,14))], [0 12.5], [], bestparams(i,:));
    tspan = 0:0.01:10; 
    Ys = deval(sol, tspan)';
    Vbest = Ys(:,4);
    Ebest = Ys(:,5)+bestparams(i,end-1);
    Mbest = Ys(:,9)+bestparams(i,end);

    % Plot individiual i
    subplot(3,8,2*i-1)
    plot(tscat,logVdat(i,:),'k^','Markerfacecolor',color(i,:),'MarkerSize',7,'Linewidth',1); hold on;
    % Change marker for imputed points
    if ismember(i,[1,3,4,5,6,7])
        plot(1,logVdat(i,2),'k^','Markerfacecolor','w','MarkerSize',7,'Linewidth',2);
    end
    if ismember(i,[3,4,5])
        plot(2,logVdat(i,3),'k^','Markerfacecolor','w','MarkerSize',7,'Linewidth',2);
    end
    if ismember(i,12)
        plot(1,logVdat(i,2),'k^','Markerfacecolor','w','MarkerSize',7,'Linewidth',2);
        plot(1,logVdat(i,2),'w_','Markerfacecolor','w','MarkerSize',10,'Linewidth',3);
    end
    fill([tspan fliplr(tspan)], [Vmin fliplr(Vmax)], color(i,:),'FaceAlpha',0.5,'EdgeColor','none'); 
    plot(tspan, log10(Vbest), 'Color',color(i,:), 'LineWidth', 2);
    xlabel('Time (d)');ylabel('Log_{10} Virus');
    set(gca,'XLim',[-0.25 8+0.5],'XTick',0:2:8,'YLim',[-0.25 8],'YTick',0:2:8,'FontName','arial','FontSize',baselinefont);
    hold off;
    subplot(3,8,2*i)
    fill([tspan fliplr(tspan)], [Emin fliplr(Emax)], color(i,:),'FaceAlpha',0.5,'EdgeColor','none'); hold on;
    plot(tscat,log10(Edat(i,:)),'ko','MarkerSize',7,'MarkerFaceColor',color(i,:),'LineWidth',1);
    plot(tspan, log10(Ebest), 'Color',color(i,:), 'LineWidth', 2);
    fill([tspan fliplr(tspan)], [Mmin fliplr(Mmax)], color(i,:),'FaceAlpha',0.5,'EdgeColor','none'); 
    plot(tscat, log10(Mdat(i,:)),'ks', 'MarkerSize',7,'MarkerFaceColor',color(i,:),'LineWidth',1);
    plot(tspan, log10(Mbest), '--','Color',color(i,:), 'LineWidth', 2);
    xlabel('Time (d)');ylabel('Log_{10} T cells');
    set(gca,'XLim',[-0.25 8+0.5],'XTick',0:2:8,'YLim',[4 8],'YTick',4:1:8,'FontName','arial','FontSize',baselinefont);
    hold off;
end

%% Figure 3 A-C, violin plots
%Define a from best parameters
a = bestparams(1:end-1,14)./bestparams(1:end-1,15);

% Create table with parameters to plot
paramtable = table(id,bestparams(1:end-1,4), bestparams(1:end-1,8),bestparams(1:end-1,12),bestparams(1:end-1,16),bestparams(1:end-1,13),a,'VariableNames', {'id','T0','beta','delta','delta_E','xi','a'});

figure;xSize = 10; ySize = 11;
set(gcf,'Position',[0 0 xSize*50 ySize*60]);

subplot(3,2,1)
config.T0.log    = true;
config.T0.label  = {'Infection size (Log_{10} T_0)'};
config.T0.xlim    = [5.5, 9.5];
config.T0.ticks = [6,7,8,9];
plot_violin(paramtable, 'T0', color,config,0.3,baselinefont)

subplot(3,2,2)
config.beta.log    = true;
config.beta.label  = {'Viral infectivity rate';'(log_{10} \beta)'};
config.beta.xlim    = [-6.5,-2.8];
config.beta.ticks = [-6,-5,-4,-3];
plot_violin(paramtable, 'beta', color,config,0.3,baselinefont)

subplot(3,2,3)
config.xi.log    = true;
config.xi.label  = {'Effector CD8^+ T cell';'expansion rate (log_{10} \xi)'};
config.xi.xlim    = [-1.5,3];
config.xi.ticks = [0,2];
plot_violin(paramtable, 'xi', color,config,0.3,baselinefont)

subplot(3,2,4)
config.a.log    = false;
config.a.label  = {'Effector CD8^+ T cell';'transition rate (a=n/\tau_E)'};
config.a.xlim    = [0,4.7];
config.a.ticks = [0,2,4];
plot_violin(paramtable, 'a', color,config,0.3,baselinefont)

subplot(3,2,5)
config.delta.log    = false;
config.delta.label  = {'Innate infected';'cell clearance rate (\delta)'};
config.delta.xlim    = [-1,5];
config.delta.ticks = [0,2,4];
plot_violin(paramtable, 'delta', color,config,0.3,baselinefont)

subplot(3,2,6)
config.delta_E.log    = true;
config.delta_E.label  = {'Effector CD8^+ T cell';'efficacy rate (log_{10} \delta_E)'};
config.delta_E.xlim    = [-3,2];
config.delta_E.ticks = [-2,0,2];
plot_violin(paramtable, 'delta_E', color,config,0.3,baselinefont)

%% Figure 3 A-B, 2D parameter plots
% Extract first digit
first_digit = floor(id / 100);

% Map directly to numeric positions
dose_num = zeros(size(id));
dose_num(first_digit == 1) = 0.75;
dose_num(first_digit == 2) = 1.25;
dose_num(first_digit == 3) = 1.75;

% Add jitter to overlapping points
mask = ismember(id, [107, 311]); 
dose_num(mask) = dose_num(mask) + 0.08;
mask = ismember(id, 112); 
dose_num(mask) = dose_num(mask) - 0.08;

% Plot T0, dose points
figure; xSize = 11; ySize = 5;
set(gcf,'Position',[0 700 xSize*50 ySize*60]);
subplot(1,2,1)
hold on;
for i = 1:length(id)
scatter(dose_num(i),log10(bestparams(i,4)),200,color(i,:),'filled','MarkerEdgeColor','k', 'LineWidth',2)
end

% Add dose as x ticks marks
xpos = [0.75, 1.25, 1.75];
labels = {
    {'3.5 x 10^6', '250 \mul'}
    {'7.0 x 10^6', '250 \mul'}
    {'7.0 x 10^6', '500 \mul'}
};

yl = ylim;
xticklabels({}) 
for i = 1:length(xpos)
    text(xpos(i), yl(1)+0.3,labels{i},'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 10);
end
ylim(yl)
xlabel({'Clinical study dose (PFU)','and inoculum volume'},'FontSize', baselinefont, 'Units','normalized','Position',[0.5 -0.15 0])
ylabel('Infection size (log_{10} T_0)')
set(gca,'YLim',[6.3,8.7],'FontName','arial','FontSize',baselinefont);

ax = gca;
ax.TickLength = [0 0];
ax.Position(2) = ax.Position(2) + 0.1;  
ax.Position(4) = ax.Position(4) - 0.1; 
hold off;

% Read in confidence interval parameters
CI_beta = xlsread('CIParameters.xlsx',1,'B2:B3601');
CI_T0 = xlsread('CIParameters.xlsx',1,'Q2:Q3601');
CI_ids = xlsread('CIParameters.xlsx',1,'A2:A3601');

% Create color matrix for confidence interval points
CI_color = zeros(numel(CI_ids),3);
    for n = 1:numel(CI_ids)
        CI_color(n,:) = patient_colors(CI_ids(n));
    end

% Plot confidence interval parameters for beta, T0
subplot(1,2,2)
hold on;
for i = 1:length(CI_ids)
scatter(log10(CI_T0(i)),log10(CI_beta(i)),30,CI_color(i,:),'filled')
end
xlabel({'Infection size';'(log_{10} T_0)'});
ylabel('Infectivity rate (log_{10} \beta)')
set(gca,'XLim',[5.5, 9.5],'YLim',[-6.3,-2.8],'YTick',[-6,-5,-4,-3],'FontName','arial','FontSize',baselinefont);
hold off; 

%% Figure 3 D
% 
% Read in confidence intervals and best fit parameters
CIparams = readtable('CIParameters.xlsx',Sheet=1);

% Caculate a
CIparams.a = CIparams.n./CIparams.tau_E;

% Choose parameters for pca
pcaparams = CIparams(:,{'ID','E0','beta','c','delta','xi','a','delta_E','K_delta_E'});

% Preprocessing: log transform large span parameters and apply z-score normalization
pcaparams{:,{'beta','c','xi','K_delta_E','delta_E'}}=log10(pcaparams{:,{'beta','c','xi','K_delta_E','delta_E'}});
scaled = normalize(pcaparams{:,2:end});

% Perform pca
[coeff,score,latent] = pca(scaled);

% Extract single representative row for each patient using the median 
agg_df = pcaparams([],:);

param_cols = pcaparams.Properties.VariableNames; 
param_cols(strcmp(param_cols,'ID')) = [];

for pid = unique(pcaparams.ID)'
    X = pcaparams(pcaparams.ID == pid, :);

    % Convert only parameter columns to numeric matrix
    Xmat = X{:, param_cols};

    % Median vector
    med = median(Xmat, 1);

    % Distances
    dists = sqrt(sum((Xmat - med).^2, 2));

    % Closest row
    [~, idx] = min(dists);

    agg_df = [agg_df; X(idx,:)];
end

df = agg_df{:,2:end};

% Extract patient IDs for aggregate df
pids = agg_df.ID;

% Standardize parameter columns
mu = mean(pcaparams{:,2:end}, 1);
sigma = std(pcaparams{:,2:end}, 0, 1);

X_agg_scaled = (df - mu) ./ sigma;

X_pca_agg_array = X_agg_scaled * coeff(:,1:8);

% Perform hierarchical clustering on parameter columns
linkage_matrix = linkage(X_pca_agg_array(:,1:2), 'ward');
cluster_idx = cluster(linkage_matrix,'maxclust',4);

% Extract patient ids for entire parameter set
patient_ids = pcaparams{:,1};

% Create color matrix for pca plot
pcacolors = zeros(length(score(:,1)),3);
for i = 1:length(score)
    pcacolors(i,:) = patient_colors(patient_ids(i));
end

% Plot PCA
figure; xSize = 15; ySize = 4;
set(gcf,'Position',[700 700 xSize*50 ySize*60]);
subplot(1,2,1)
hold on
scatter(score(:,1),score(:,2),50,pcacolors,'filled')
xlabel(sprintf('PC1 (%.0f%%)', 100*latent(1)/sum(latent)));
ylabel(sprintf('PC2 (%.0f%%)', 100*latent(2)/sum(latent)));
set(gca,'Xlim',[-3.8,3.5],'XTick',[-3,-2,-1,0,1,2,3],'Ylim',[-2.2,4.3],'YTick',[-2,0,2,4],'FontName','arial','FontSize',baselinefont);

%Assign every individual point to its patient's cluster
point_cluster = zeros(length(patient_ids),1);
for i = 1:length(pids)
    pid = pids(i);
    idx = patient_ids == pid;
    point_cluster(idx) = cluster_idx(i);
end

% Plot cluster median and boundary

nClusters = max(cluster_idx);
for k = 1:nClusters
    idx = point_cluster == k;
    x = score(idx,1);
    y = score(idx,2);
    cluster_median = [median(x), median(y)];
    plot(cluster_median(1),cluster_median(2),'kx','MarkerSize',8,'LineWidth',3);
    if numel(x) >= 3
        hull = convhull(x,y);
        plot(x(hull),y(hull),'k:','LineWidth',2);
    elseif numel(x) == 2
        plot(x,y,'k:','LineWidth',1.5);
    end
end
hold off

% Plot PCA loadings
loading_labels = { ...
    '$E_0$', ...
    '$\beta$', ...
    '$c$', ...
    '$\delta$', ...
    '$\xi$', ...
    '$a$', ...
    '$\delta_E$', ...
    '$K_{\delta_E}$'};
subplot(1,2,2)
hold on;
for i = 1:size(coeff,1)
    quiver(0, 0, coeff(i,1), coeff(i,2), 0, 'k', 'LineWidth', 1.2, 'MaxHeadSize', 0.2);

    text(1.2*coeff(i,1), 1.2*coeff(i,2), loading_labels{i}, 'FontName','arial','FontSize', baselinefont, 'Interpreter', 'latex', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
xlabel(sprintf('PC1 (%.0f%%)',100*latent(1)/sum(latent)));
ylabel(sprintf('PC2 (%.0f%%)',100*latent(2)/sum(latent)));
set(gca,'Xlim',[-1 1],'XTick',[-1,-0.75,-0.5,-0.25,0,0.25,0.5,0.75,1],'Ylim',[-1 1],'YTick',[-1,-0.75,-0.5,-0.25,0,0.25,0.5,0.75,1],'FontName','arial','FontSize',baselinefont);
hold off

%% Figure 3 E
figure;
% Plot dendrogram
xSize = 19; ySize = 2.5;
customOrder = [5 11 1 2 8 9 12 10 3 6 4 7];
hold on
[H,~,outperm] = dendrogram(linkage_matrix, 0, 'Reorder', customOrder);
set(gcf,'Position',[700 400 xSize*50 ySize*60]);
set(H, 'Color', [0 0 0], 'LineWidth', 1.5, 'LineStyle', '--');
ylabel('Distance')
set(gca, 'XTickLabel', pids(outperm),'FontName','arial','FontSize',baselinefont, 'YTick',[0 2 4 6]);
hold off

%% Figure 3 F
patient_cluster = [2 2 3 4 1 4 5 2 2 3 1 2];
nClusters = max(patient_cluster);
figure;
hold on;
xSize = 19; ySize = 4;
set(gcf,'Position',[700 0 xSize*50 ySize*60]);
% Store axes handles
axV = gobjects(1,nClusters);
axT = gobjects(1,nClusters);
for k = 1:nClusters
    inds = find(patient_cluster == k);
    % Virus subplot
    axV(k) = subplot(2,nClusters,k);
    hold(axV(k),'on');
    % T-cell subplot
    axT(k) = subplot(2,nClusters,nClusters+k);
    hold(axT(k),'on');
    % Plot each patient in this cluster
    for jj = 1:length(inds)
        i = inds(jj);
        sol = dde23(@DDE_I1, bestparams(i,22), [bestparams(i,4) 75 0 0 0 bestparams(i,3) 0 0 0 zeros(1,bestparams(i,14))],[0 12.5], [], bestparams(i,:));
        tspan = 0:0.01:10;
        Ys = deval(sol,tspan)';
        Vbest = Ys(:,4);
        Ebest = Ys(:,5) + bestparams(i,end-1);

        Vmax = Vminmax(2*i+1,:);
        Vmin = Vminmax(2*i+2,:);
        Emax = Eminmax(2*i+1,:);
        Emin = Eminmax(2*i+2,:);

        plot(axV(k),tscat,logVdat(i,:),'k^','MarkerFaceColor',color(i,:),'MarkerSize',7,'LineWidth',1);
        plot(axV(k),tspan,log10(Vbest),'Color',color(i,:),'LineWidth',2);
        fill(axV(k),[tspan fliplr(tspan)], [Vmin fliplr(Vmax)], color(i,:),'FaceAlpha',0.5,'EdgeColor','none'); 

        plot(axT(k),tscat,log10(Edat(i,:)),'ko','MarkerFaceColor',color(i,:),'MarkerSize',7,'LineWidth',1);
        plot(axT(k),tspan,log10(Ebest),'Color',color(i,:),'LineWidth',2);
        fill(axT(k),[tspan fliplr(tspan)], [Emin fliplr(Emax)], color(i,:),'FaceAlpha',0.5,'EdgeColor','none'); hold on;
    end
end
% Format Virus axes
for k = 1:nClusters

    set(axV(k),'XLim',[-0.25 8.5],'XTick',0:2:8,'YLim',[-0.25 8],'YTick',0:2:8,'FontName','Arial','FontSize',baselinefont,'Box','on');
    xlabel(axV(k),'Time (d)');
    if k == 1
        ylabel(axV(k),{'Log_{10} Virus';'(copies/ml)'});
    else
        ylabel(axT(k),'');
    end

    if k == 1
        title(axV(k),sprintf('Group %d',k));
        elseif k == 2
            title(axV(k),'Group 2 A');
        elseif k == 3 
                title(axV(k),'Group 2B');
        else
            title(axV(k),sprintf('Group %d',k-1));
    end
end

% Format T cell axes
for k = 1:nClusters

    set(axT(k),'XLim',[-0.25 8.5],'XTick',0:2:8,'YLim',[4 8],'YTick',4:1:8,'FontName','Arial','FontSize',baselinefont,'Box','on');
    xlabel(axT(k),'Time (d)');
    if k == 1
        ylabel(axT(k),{'Log_{10} CD8^+','T cells (scaled)'});
    else
        ylabel(axT(k),'');
    end
end
hold off

%% Figure 4 A
% Load density dependent model parameters and Cohort 2 data
ddparamsC1 = xlsread('Supplementary Data 2','Sheet1','A3:L14');
ddparamsC2 = xlsread('Supplementary Data 2','Sheet1','A20:L48');
C2decayday = [3,2,4,4,2,2,5,2,3,4,4,4,2,2,3,4,4,5,2,2,3,2,3,3,3,2,4,3,2];
C2decayrate = [1.44E+07,9.76E+06,1.58E+07,1.22E+07,1.36E+07,1.26E+07,7.45E+06,1.28E+07,1.83E+07,4.36E+06,2.18E+07,8359700,4.57E+06,9428500,11498000,4526300,4412800,1194700,8.68E+06,4961900,7406700,13744000,9506100,4808100,4.10E+06,23250662,12279328,14941000,6.80E+06];
C1decayday = [5,5,6,5,5,3,3,3,5,5,2,0,5];
C1decayrate = [2.12E+06,1.05E+07,2.39E+07,1.83E+07,7920477,2.09E+06,2.44E+07,1.51E+07,1.73E+07,3.88E+06,4096037,0.00E+00,8.16E+06];
C2id = ddparamsC2(:,1);
C2data = xlsread('Cohort2Data', 'A2:F353');


q = 1;
for i = [2,5,6,11,21,26]

    [t,sol_J] = ode23(@DDE_DD, [0 8], [ddparamsC2(i,2),75,0,0], [], ddparamsC2(i,:));
    
    C2Vdat = C2data((i-1)*8+1:i*8,3);
    C2Vdat(C2Vdat<1)=1;
    C2logVdat = log10(C2Vdat);
    C2logVdat(C2logVdat<0)=0;
    C2Sdat = C2data((i-1)*8+1:i*8,6);
    
    Vs_J = sol_J(:,4);
    Vs_J = log10(Vs_J);
    Vs_J(Vs_J < 0) = 0;
    I1s_J = sol_J(:,2);
    I2s_J = sol_J(:,3);
    
    decaytime = C2decayday(i);
    alpha = ddparamsC2(i,end);
    decay_rate = C2decayrate(i);
    
    SS = zeros(length(t),1);
    time = t';
    
    cauc1 = cumtrapz(time,sol_J(:,2));
    cauc2 = cumtrapz(time,sol_J(:,3));
    cauc = alpha*(cauc1+cauc2);
    decay_start = find(time>=decaytime,1); 
    cauc(decay_start:end) = cauc(decay_start);
    t0 = time(decay_start);
    t_rem = time(decay_start:end) - t0;
    decrease = decay_rate * t_rem;
    adjusted = cauc;
    adjusted(decay_start:end) = cauc(decay_start:end) - decrease';
    adjusted = max(adjusted, 0);
    SS(:,1)= adjusted;
    
    % Plot C2 density dependent fit
    figure(12);xSize = 8; ySize = 5;
    set(gcf,'Position',[0 700 xSize*50 ySize*55]);
    subplot(2,3,q)
    plot(tscat,C2logVdat,'k^','Markerfacecolor','k','Markersize',10); 
    hold on
    plot(t,Vs_J,'k','LineWidth',2);
    xlabel('Time (d)');ylabel('Log_{10} Virus');
    set(gca,'Xlim',[-0.25 8], 'Ylim',[-0.25 8],'Fontsize',baselinefont,'XTick',0:2:8,'YTick',0:2:8,'FontName','arial');
    title(ddparamsC2(i,1))

%% Figure 4 C,D
    % Plot C2 symptom scores
    figure(13);xSize = 22; ySize = 7;
    set(gcf,'Position',[0 0 xSize*50 ySize*55]);
    subplot(3,6,q)
    hold on;
    yyaxis left
    plot(tscat,C2Sdat,'k+','Markerfacecolor','k','Markersize',7,'LineWidth',3); 
    set(gca,'Xlim',[0 8], 'Ylim',[-0.5 21.25],'Fontsize',baselinefont); 
    xlabel('Time (d)');ylabel('Symptom Score');
    hold on;
    yyaxis right
    plot(t,SS,'k','LineWidth',2);
    set(gca,'Xlim',[-0.25 8], 'Ylim',[-2e6 9e7],'Fontsize',baselinefont,'XTick',0:2:8,'YTick',0:2:8,'FontName','arial');
    title(ddparamsC2(i,1))
    ax = gca;
    ax.YAxis(2).Visible = 'off';
    ax.YAxis(1).Color = 'k';
    hold off;
    q=q+1;

end

% Plot C1 symptom scores
q=1;
for i = 1:12
[t,sol_J] = ode23(@DDE_DD, [0 8], [ddparamsC1(i,2),75,0,0], [], ddparamsC1(i,:));

I1s_J = sol_J(:,2);
I2s_J = sol_J(:,3);

decaytime = C1decayday(i);
alpha = ddparamsC1(i,end);
decay_rate = C1decayrate(i);

SS = zeros(length(t),1);
time = t';

cauc1 = cumtrapz(time,sol_J(:,2));
cauc2 = cumtrapz(time,sol_J(:,3));
cauc = alpha*(cauc1+cauc2);
decay_start = find(time>=decaytime,1); 
cauc(decay_start:end) = cauc(decay_start);
t0 = time(decay_start);
t_rem = time(decay_start:end) - t0;
decrease = decay_rate * t_rem;
adjusted = cauc;
adjusted(decay_start:end) = cauc(decay_start:end) - decrease';
adjusted = max(adjusted, 0);

SS(:,1)= adjusted;


figure(13);
subplot(3,6,q+6)
set(gcf,'Position',[0 0 xSize*50 ySize*55]);
hold on;
yyaxis left
plot(tscat,Sdat(i,:),'k+','Markerfacecolor','k','Markersize',7,'LineWidth',3); 
set(gca,'Xlim',[0 8], 'Ylim',[-0.5 21.25],'Fontsize',baselinefont); 
xlabel('Time (d)');ylabel('Symptom Score');
hold on;
yyaxis right
plot(t,SS,'Color',color(i,:),'LineWidth',2);
set(gca,'Xlim',[-0.25 8], 'Ylim',[-2e6 9e7],'Fontsize',baselinefont,'XTick',0:2:8,'YTick',0:2:8,'FontName','arial');
title(ddparamsC1(i,1))
ax = gca;
ax.YAxis(2).Visible = 'off';
ax.YAxis(1).Color = 'k';
hold off;
q=q+1;

end

%% Figure 4 B,E
% Define delta/KdeltaE
C1deltaKd = ddparamsC1(:,10)./ddparamsC1(:,11);
C2deltaKd = ddparamsC2(:,10)./ddparamsC2(:,11);

% Create parameter tables 
C1params = table(id,ddparamsC1(:,6),C1deltaKd, ddparamsC1(:,12),'VariableNames', {'id','beta','deltaKd','SS'});
C2params = table(C2id(1:end-1),ddparamsC2(1:end-1,6),C2deltaKd(1:end-1),ddparamsC2(1:end-1,12), 'VariableNames', {'id','beta','deltaKd','SS'});

% Plot violin plots
figure; xSize = 12; ySize = 4;
set(gcf,'Position',[700 700 xSize*50 ySize*55]);
subplot(1,3,1)
config.beta.log    = true;
config.beta.label  = {'Viral infectivity rate (log_{10} \beta)'};
config.beta.xlim    = [-5.5 -1.5];
config.beta.ticks = [-5,-4,-3,-2];
plot_violin_C1_vs_C2(C1params,C2params, 'beta', patient_colors,config,0.8,baselinefont)
config.deltaKd.log    = true;
config.deltaKd.label  = {'Infected cell clearance (log_{10} \delta/K_{\delta})'};
config.deltaKd.xlim    = [-0.2 4.2];
config.deltaKd.ticks = [0 1 2 3 4];
subplot(1,3,2)
plot_violin_C1_vs_C2(C1params,C2params, 'deltaKd', patient_colors,config,0.8,baselinefont)
config.SS.log    = false;
config.SS.label  = {'Symptom Scaling Factor'};
config.SS.xlim    = [-2.5 22];
config.SS.ticks = [0 5 10 15 20];
subplot(1,3,3)
plot_violin_C1_vs_C2(C1params,C2params, 'SS', patient_colors,config,0.8,baselinefont)

%% Figure 4 F
% Subtract baseline from TNFa, IL-6, monocytes, and neutrophils
T_matrix = reshape(C1dat(:,7), 8, []);
T_matrix = T_matrix - T_matrix(1, :);
TNFa = T_matrix(:);
TNFa(TNFa<0)=NaN;
TNFa(TNFa==0)=NaN;

I_matrix = reshape(C1dat(:,8), 8, []);
I_matrix = I_matrix - I_matrix(1, :);
IL6 = I_matrix(:);
IL6(IL6<0)=NaN;
IL6(IL6==0)=NaN;

N_matrix = reshape(C1dat(:,9), 8, []);
N_matrix = N_matrix - N_matrix(1, :);
Neut = N_matrix(:);
Neut(Neut<0)=NaN;
Neut(Neut==0)=NaN;

M_matrix = reshape(C1dat(:,10), 8, []);
M_matrix = M_matrix - M_matrix(1, :);
Mono = M_matrix(:);
Mono(Mono<0)=NaN;
Mono(Mono==0)=NaN;

% Make table with TNFa, IL-6, monocytes, and neutrophils and symptom scores 
symptomstats = table(C1dat(:,1),C1dat(:,6), TNFa, IL6, Neut, Mono, 'VariableNames', {'id','SS','TNFa','IL6','Neut','Mono'});

figure; xSize = 15; ySize = 3.5;
set(gcf,'Position',[700 0 xSize*50 ySize*60]);
subplot(1,4,1)
config.SS.log    = false;
config.SS.label  = {'Symptom Score'};
config.SS.xlim    = [-1 21];
config.SS.ticks = [0 5 10 15 20];
config.TNFa.log    = true;
config.TNFa.label  = {'TNF-\alpha over'; 'baseline (log_{10} RFU)'};
config.TNFa.xlim    = [-0.5 2.5];
config.TNFa.ticks = [0 1 2];
plot_correlations(symptomstats,'TNFa','SS',patient_colors,config,baselinefont,'top')
subplot(1,4,2)
config.IL6.log    = true;
config.IL6.label  = {'IL-6 over'; 'baseline (log_{10} RFU)'};
config.IL6.xlim    = [-0.3 2.8];
config.IL6.ticks = [0 1 2];
plot_correlations(symptomstats,'IL6','SS',patient_colors,config,baselinefont,'top')
subplot(1,4,3)
config.Mono.log    = false;
config.Mono.label  = {'Monocyte'; 'abundance over';'baseline'};
config.Mono.xlim    = [-0.02 0.7];
config.Mono.ticks = [0.0 0.25 0.50];
plot_correlations(symptomstats,'Mono','SS',patient_colors,config,baselinefont,'top')
subplot(1,4,4)
config.Neut.log    = false;
config.Neut.label  = {'Neutrophil'; 'abundance over';'baseline'};
config.Neut.xlim    = [-0.02 3.5];
config.Neut.ticks = [0 1 2 3];
plot_correlations(symptomstats,'Neut','SS',patient_colors,config,baselinefont,'top')

%% ------------------------------------------------------------------------ 
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
%  
%  Figure 1, 2 B-C, 3, 4
%
%  Code Copyright (2026): Nicole Bruce and Amber M. Smith
%  Last updated: 13 December 2026
% -------------------------------------------------------------------------
