%% ------------------------------------------------------------------------ 
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
%  
%  Figure S1-S5
%
%  Code Copyright (2026): Nicole Bruce and Amber M. Smith
%  Last updated: 13 December 2026
% -------------------------------------------------------------------------


clear all
close all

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

%% Plot Figure S1
% Read in censored fit with LOD parameters
CIparamsLOD = readtable('CIParameters.xlsx',Sheet=2);

% Caculate a
CIparamsLOD.a = CIparamsLOD.n./CIparamsLOD.tau_E;

% Choose parameters for pca
pcaparams = CIparamsLOD(:,{'ID','E0','beta','c','delta','xi','a','delta_E','K_delta_E'});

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
subplot(1,2,2)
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

LODparams = xlsread('CIParameters.xlsx','LOD Best Fit', 'B3:Y15');

MyT=[];
MyI1=[];
MyI2=[];
MyV=[];
MyCD8=[];
MyCDM=[];

minmax = dlmread('LODminmax.txt');
% 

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

% Plot individual model fits
tmax = 7;
tscat = [0,1:tmax];
figure;xSize = 20; ySize = 3;
set(gcf,'Position',[500 400 xSize*50 ySize*60]);
q=1;
for i =[1,4]

    % Get confidence intervals for individual i
    Vmin = minmax(4*q-3,:);
    Vmin(Vmin<=1)=0.1;
    Vmin=log10(Vmin);
    Vmax = minmax(4*q-2,:);
    Vmax(Vmax<=1)=0.1;
    Vmax=log10(Vmax);
    Emin = log10(minmax(4*q-1,:));
    Emax = log10(minmax(4*q,:));
   
    % Run best fit parameters for individual i
    sol = dde23( @DDE_I1, bestparams(i,22), [bestparams(i,4) 75 0 0 0 bestparams(i,3) 0 0 0 zeros(1,bestparams(i,14))], [0 12.5], [], bestparams(i,:));
    tspan = 0:0.01:10; 
    Ys = deval(sol, tspan)';
    Vbest = Ys(:,4);
    Ebest = Ys(:,5)+bestparams(i,end-1);

    % Plot individiual i
    
    subplot(1,4,2*q-1)
    plot(tscat,logVdat(i,:),'k^','Markerfacecolor',color(i,:),'MarkerSize',7,'Linewidth',1); hold on;
    % Change marker for imputed points
    if ismember(i,[1,3,4,5,6,7])
        plot(1,logVdat(i,2),'k^','Markerfacecolor','w','MarkerSize',7,'Linewidth',2);
    end
    if ismember(i,[3,4,5])
        plot(2,logVdat(i,3),'k^','Markerfacecolor','w','MarkerSize',7,'Linewidth',2);
    end
    plot(tspan, log10(Vbest), 'Color','k', 'LineWidth', 2);
    xlabel('Time (d)');ylabel('Log_{10} Virus');
    set(gca,'XLim',[-0.25 8+0.5],'XTick',0:2:8,'YLim',[-0.25 8],'YTick',0:2:8,'FontName','arial','FontSize',baselinefont);
    subplot(1,4,2*q)
    hold on;
    plot(tscat,log10(Edat(i,:)),'ko','MarkerSize',7,'MarkerFaceColor',color(i,:),'LineWidth',1);
    plot(tspan, log10(Ebest), 'Color','k', 'LineWidth', 2);
    xlabel('Time (d)');ylabel('Log_{10} T cells');
    set(gca,'XLim',[-0.25 8+0.5],'XTick',0:2:8,'YLim',[4 8],'YTick',4:1:8,'FontName','arial','FontSize',baselinefont);
   
    % Run best fit parameters for individual i
    sol = dde23( @DDE_I1, LODparams(i,22), [LODparams(i,4) 75 0 0 0 LODparams(i,3) 0 0 0 zeros(1,LODparams(i,14))], [0 12.5], [], LODparams(i,:));
    tspan = 0:0.01:10; 
    Ys = deval(sol, tspan)';
    Vbest = Ys(:,4);
    Ebest = Ys(:,5)+LODparams(i,end-1);
    
    tmaxm = 12;
    tspanmm = 0:0.1:tmaxm;

    % Plot individiual i
    subplot(1,4,2*q-1)
    hold on
    fill([tspanmm fliplr(tspanmm)], [Vmin fliplr(Vmax)], color(i,:),'FaceAlpha',0.5,'EdgeColor','none'); 
    plot(tspan, log10(Vbest), 'Color',color(i,:), 'LineWidth', 2);
    xlabel('Time (d)');ylabel({'Log_{10} Virus','(copies/ml)'});
    set(gca,'XLim',[-0.25 8+0.5],'XTick',0:2:8,'YLim',[-0.25 8],'YTick',0:2:8,'FontName','arial','FontSize',baselinefont,'TickDir','out');
    box off;
    subplot(1,4,2*q)
    fill([tspanmm fliplr(tspanmm)], [Emin fliplr(Emax)], color(i,:),'FaceAlpha',0.5,'EdgeColor','none'); hold on;
    plot(tspan, log10(Ebest), 'Color',color(i,:), 'LineWidth', 2);
    xlabel('Time (d)');ylabel({'Log_{10} CD8^+', 'T cells (scaled)'});
    set(gca,'XLim',[-0.25 8+0.5],'XTick',0:2:8,'YLim',[4 8],'YTick',4:1:8,'FontName','arial','FontSize',baselinefont,'TickDir','out');
    box off;
    q=q+1;

end

    
%% Plot Figure S3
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
    % valid = ~isnan(V);
    % V = V(valid);
    caucV = cumtrapz(V);
    VirusExposure(i)=caucV(end);
end   

% Find AUC Effector T cells
AUCE = zeros(12,1);
for i = 1:12
    E= Edat(i,:);
    %valid = ~isnan(E);
    %E = E(valid);
    caucE = cumtrapz(E);
    AUCE(i)=caucE(end);
end   

AUCM = [7.593030,7.097216,6.980700,7.263275,6.857782,6.252000,7.457657,7.218502,7.056985,7.414291,6.949975,6.521012]';
AUCE = [6.515321,NaN,6.219286,7.705803,NaN,6.905814,7.667450,6.941964,NaN,6.430120,6.079345,6.815994]';

% Create table of summary statistics
sumstats = table(id,Edat(:,1), Mdat(:,1),max(Vdat, [], 2),InfectionRes,VirusExposure,max(Edat, [],2),max(Mdat, [],2),AUCE,AUCM, 'VariableNames', {'id','E0', 'M0','PeakV','InfectionRes','VirusExposure','PeakE','PeakM','AUCE','AUCM'});

config = struct();

figure;xSize = 24; ySize = 3.5;
set(gcf,'Position',[800 500 xSize*50 ySize*60]);

config.PeakV.log    = true;
config.PeakV.label  = {'Peak Virus'; 'log_{10} copies/ml'};
config.PeakV.xlim    = [4.6 7.5];
config.PeakV.ticks = [5.0,5.5,6.0,6.5,7.0,7.5];
config.PeakV.xlim    = [4.6 7.5];
config.M0.log    = true;
config.M0.label  = {'Baseline Memory'; 'CD8^+ T cells (log_{10})'};
config.M0.xlim    = [5.1 7.6];
config.M0.ticks = [6,7];
subplot(1,5,1)
plot_correlations(sumstats,'M0','PeakV',patient_colors,config,baselinefont)

config.VirusExposure.log    = true;
config.VirusExposure.label  = {'Virus Exposure'; '(log_{10} AUC)'};
config.VirusExposure.xlim    = [4 8];
config.VirusExposure.ticks = [4,5,6,7,8];
config.PeakM.log    = true;
config.PeakM.label  = {'Peak Memory'; 'CD8^+ T cells (log_{10})'};
config.PeakM.xlim    = [6 8];
config.PeakM.ticks = [6.0,6.5,7.0,7.5,8.0];
subplot(1,5,2)
plot_correlations(sumstats,'PeakM','VirusExposure',patient_colors,config,baselinefont)

config.InfectionRes.log    = false;
config.InfectionRes.label  = {'Day of Infection'; 'Resolution'};
config.InfectionRes.xlim    = [3 8];
config.InfectionRes.ticks = [3,4,5,6,7,8];
subplot(1,5,3)
plot_correlations(sumstats,'M0','InfectionRes',patient_colors,config,baselinefont)

config.PeakE.log    = true;
config.PeakE.label  = {'Peak Effector'; 'CD8^+ T cells (log_{10})'};
config.PeakE.xlim    = [5 8];
config.PeakE.ticks = [5,6,7,8];

config.E0.log    = true;
config.E0.label  = {'Baseline Effector'; 'CD8^+ T cells (log_{10})'};
config.E0.xlim    = [4 6.7];
config.E0.ticks = [4.0,5.0,6.0];
subplot(1,5,4)
plot_correlations(sumstats,'PeakE','PeakM',patient_colors,config,baselinefont)

config.AUCE.log    = false;
config.AUCE.label  = {'AUC Effector'; 'CD8^+ T cells (log_{10})'};
config.AUCE.xlim    = [6 8];
config.AUCE.ticks = [6.0,6.5,7.0,7.5,8.0];
config.AUCM.log    = false;
config.AUCM.label  = {'AUC Memory'; 'CD8^+ T cells (log_{10})'};
config.AUCM.xlim    = [6.1 8];
config.AUCM.ticks = [6.0,6.5,7.0,7.5];
subplot(1,5,5)
plot_correlations(sumstats,'AUCE','AUCM',patient_colors,config,baselinefont)

%% Plot Figure S4
paramtable = table(id,bestparams(1:end-1,10),bestparams(1:end-1,17),bestparams(1:end-1,15),bestparams(1:end-1,21),bestparams(1:end-1,22),bestparams(1:end-1,18)+0.001,bestparams(1:end-1,19),bestparams(1:end-1,20),'VariableNames', {'id','c','Kd','tauE','zeta','tauM','sigma','Ksigma','dr'});

figure;xSize = 16; ySize = 7;
set(gcf,'Position',[800 0 xSize*50 ySize*60]);

subplot(2,4,1)
config.c.log    = true;
config.c.label  = {'Viral clearance rate';'Log_{10} c'};
config.c.xlim    = [0.5, 2.3];
config.c.ticks = [0.5,1.0,1.5,2.0];
plot_violin(paramtable, 'c', color,config,0.3,baselinefont)

subplot(2,4,2)
config.Kd.log    = true;
config.Kd.label  = {'CD8-mediated clearance';'half-saturation constant';'Log_{10} K_{\deltaE}'};
config.Kd.xlim    = [1 7];
config.Kd.ticks = [2 4 6];
plot_violin(paramtable, 'Kd', color,config,0.3,baselinefont)

subplot(2,4,3)
config.tauE.log    = false;
config.tauE.label  = {'Effector CD8^+ T cell';'differentiation time delay';'\tau_E'};
config.tauE.xlim    = [0.7 6.5];
config.tauE.ticks = [2 4 6];
plot_violin(paramtable, 'tauE', color,config,0.3,baselinefont)

subplot(2,4,4)
config.zeta.log    = false;
config.zeta.label  = {'Memory CD8^+ T cell';'formation rate';'\zeta'};
config.zeta.xlim    = [-3 10];
config.zeta.ticks = [0 5 10];
plot_violin(paramtable, 'zeta', color,config,0.3,baselinefont)

subplot(2,4,5)
config.tauM.log    = false;
config.tauM.label  = {'Memory CD8^+ T cell';'time delay';'\tau_M'};
config.tauM.xlim    = [-0.3 1];
config.tauM.ticks = [0 0.5 1];
plot_violin(paramtable, 'tauM', color,config,0.3,baselinefont)

subplot(2,4,6)
config.sigma.log    = true;
config.sigma.label  = {'Memory CD8^+ T cell';'reactivation rate';'Log_{10} \sigma'};
config.sigma.xlim    = [-2.3 0];
config.sigma.ticks = [-2 -1 0];
plot_violin(paramtable, 'sigma', color,config,0.3,baselinefont)

subplot(2,4,7)
config.Ksigma.log    = true;
config.Ksigma.label  = {'Memory CD8 T reactivation';'half-saturation constant';'Log_{10} K_\sigma'};
config.Ksigma.xlim    = [1.2 5.5];
config.Ksigma.ticks = [2 4];
plot_violin(paramtable, 'Ksigma', color,config,0.3,baselinefont)

subplot(2,4,8)
config.dr.log    = false;
config.dr.label  = {'Effector Memory';'CD8^+ T cell decay rate';'d_R'};
config.dr.xlim    = [0 3.2];
config.dr.ticks = [0 1 2 3];
plot_violin(paramtable, 'dr', color,config,0.3,baselinefont)

%% Plot Figure S5
% Read in confidence interval parameters
CI_beta = xlsread('CIParameters.xlsx',1,'B2:B3601');
CI_delta = xlsread('CIParameters.xlsx',1,'F2:F3601');
CI_ids = xlsread('CIParameters.xlsx',1,'A2:A3601');

% Create color matrix for confidence interval points
CI_color = zeros(numel(CI_ids),3);
    for n = 1:numel(CI_ids)
        CI_color(n,:) = patient_colors(CI_ids(n));
    end

% Plot confidence interval parameters for beta, T0
figure; xSize = 12; ySize = 4;
set(gcf,'Position',[900 700 xSize*50 ySize*55]);
subplot(1,2,1)
hold on;
for i = 1:length(CI_ids)
scatter(log10(CI_beta(i)),CI_delta(i),30,CI_color(i,:),'filled')
end
xlabel({'Viral infectivity rate' ;'(log_{10} \beta)'});
ylabel({'Innate infected cell' ;'clearance rate (\delta)'})
set(gca,'XLim',[-6.3, -2.8],'YLim',[-0.5,4.5],'YTick',[0,2,4],'XTick',[-6,-5,-4,-3],'FontName','arial','FontSize',baselinefont,'TickDir','out');
hold off; 

% Read in confidence interval parameters
CI_xi = xlsread('CIParameters.xlsx',1,'G2:G3601');
CI_delta_E = xlsread('CIParameters.xlsx',1,'I2:I3601');

% Plot confidence interval parameters for beta, T0
subplot(1,2,2)
hold on;
for i = 1:length(CI_ids)
scatter(log10(CI_xi(i)),log10(CI_delta_E(i)),30,CI_color(i,:),'filled')
end
xlabel({'Effector CD8^+ T cell';'expansion rate (log_{10} \xi)'});
ylabel({'Effector CD8^+ T cell';'efficacy rate (log_{10} \delta_E)'})
set(gca,'XLim',[-1, 2.5],'YLim',[-3,1.1],'FontName','arial','FontSize',baselinefont,'TickDir','out');
hold off; 

%% Plot Figure S6 A
% Load density dependent model parameters and Cohort 2 data
ddparamsC1 = xlsread('Supplementary Data 2','Sheet1','A3:L14');
ddparamsC2 = xlsread('Supplementary Data 2','Sheet1','A20:L48');
C2decayday = [3,2,4,4,2,2,5,2,3,4,4,4,2,2,3,4,4,5,2,2,3,2,3,3,3,2,0,3,2];
C2decayrate = [1.44E+07,9.76E+06,1.58E+07,1.22E+07,1.36E+07,1.26E+07,7.45E+06,1.28E+07,1.83E+07,4.36E+06,2.18E+07,8359700,4.57E+06,9428500,11498000,4526300,4412800,1194700,8.68E+06,4961900,7406700,13744000,9506100,4808100,4.10E+06,23250662,0,14941000,6.80E+06];
C2id = ddparamsC2(:,1);
C2data = xlsread('Cohort2Data', 'A2:F353');


q = 1;
for i = [1,3,4,7,8,9,10,12,13,14,15,16,17,18,19,20,22,23,24,25,27,28]

    [t,sol_J] = ode23(@DDE_DD, [0 8], [ddparamsC2(i,2),75,0,0], [], ddparamsC2(i,:));

    C2Vdat = C2data((i-1)*8+1:i*8,3);
    C2Vdat(C2Vdat<1)=1;
    C2logVdat = log10(C2Vdat);
    C2logVdat(logVdat<0)=0;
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
    figure(6);xSize = 17; ySize = 10;
    set(gcf,'Position',[0 700 xSize*50 ySize*55]);
    subplot(4,6,q)
    plot(tscat,C2logVdat,'k^','Markerfacecolor','k','Markersize',10); 
    hold on
    plot(t,Vs_J,'k','LineWidth',2);
    xlabel('Time (d)');ylabel('Log_{10} Virus');
    set(gca,'Xlim',[-0.25 8], 'Ylim',[-0.25 8],'Fontsize',baselinefont,'XTick',0:2:8,'YTick',0:2:8,'FontName','arial');
    title(ddparamsC2(i,1))

    %% Plot Figure S7
    % Plot C2 symptom scores
    figure(7);xSize = 22; ySize = 9.5;
    set(gcf,'Position',[0 0 xSize*50 ySize*55]);
    subplot(4,6,q)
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

%% Plot Figure S6 B

C1params = table(id,ddparamsC1(:,2),ddparamsC1(:,8),'VariableNames', {'id','T0','c'});
C2params = table(C2id(1:end-1),ddparamsC2(1:end-1,2),ddparamsC2(1:end-1,8), 'VariableNames', {'id','T0','c'});

% Plot violin plots
figure; xSize = 12; ySize = 4;
set(gcf,'Position',[900 700 xSize*50 ySize*55]);
subplot(1,2,1)
config.T0.log    = true;
config.T0.label  = {'Infection size (log_{10} T_0)'};
config.T0.xlim    = [5.8 9];
config.T0.ticks = [6.0 6.5 7.0 7.5 8.0 8.5];
plot_violin_C1_vs_C2(C1params,C2params, 'T0', patient_colors,config,0.8,baselinefont)
subplot(1,2,2)
config.c.log    = true;
config.c.label  = {'Virus clearance rate';'(log_{10} c)'};
config.c.xlim    = [0 2.3];
config.c.ticks = [0.5 1.0 1.5 2.0];
plot_violin_C1_vs_C2(C1params,C2params, 'c', patient_colors,config,0.8,baselinefont)

%% ------------------------------------------------------------------------ 
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
%  
%  Figure S1-S5
%
%  Code Copyright (2026): Nicole Bruce and Amber M. Smith
%  Last updated: 13 December 2026
% -------------------------------------------------------------------------
