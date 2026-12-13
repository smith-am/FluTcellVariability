function plot_violin_C1_vs_C2(C1, C2, parameter, patient_colors, config, h, baselinefont)

%% ------------------------------------------------------------------------ 
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
%  
%  Used to make violin plots in Figure 4 B, 4 E, and S4 B
%
%  Code Copyright (2026): Nicole Bruce and Amber M. Smith
%  Last updated: 13 December 2026
% -------------------------------------------------------------------------

    % Extract data
    x_C1 = C1.(parameter);
    ids_C1 = C1.id;

    x_C2 = C2.(parameter);
    ids_C2 = C2.id;

    % Log transform
    if config.(parameter).log == true
        x_C1 = log10(x_C1);
        x_C2 = log10(x_C2);
    end
    ax = gca;
    hold(ax,'on');
   
    % Violin plotting parameters
    violin_width = 0.40;
    padding_fraction = 0.10;
    end_width = 0.01;

    % Cohort 1 violin
    x0 = 1;
    if numel(x_C1) >= 2 && std(x_C1) > 0
        % Data range
        data_range = max(x_C1) - min(x_C1);
        % Extend beyond actual min/max
        padding = padding_fraction * data_range;
        if padding == 0
            padding = 0.1;
        end
        lower_limit = min(x_C1) - padding;
        upper_limit = max(x_C1) + padding;
        % KDE grid
        x_grid = linspace(lower_limit, upper_limit, 500);
        bandwidth = h * std(x_C1);
        [density, x_vals] = ksdensity(x_C1, x_grid,'Bandwidth', bandwidth);
        % Normalize
        density = density ./ max(density);
        % Scale
        density = density * violin_width;
        % Flat ends
        density(1) = end_width;
        density(end) = end_width;
        % Construct violin
        x_left = x0 - density;
        x_right = x0 + density;
        fill([x_left fliplr(x_right)],[x_vals fliplr(x_vals)],[0.7 0.7 0.7],'FaceAlpha',0.5,'EdgeColor',[0.4 0.4 0.4],'LineWidth',2);
    end

    % Cohort 2 violin
    x0 = 2;
    if numel(x_C2) >= 2 && std(x_C2) > 0
        % Data range
        data_range = max(x_C2) - min(x_C2);
        % Extend beyond actual min/max
        padding = padding_fraction * data_range;
        if padding == 0
            padding = 0.1;
        end
        lower_limit = min(x_C2) - padding;
        upper_limit = max(x_C2) + padding;
        % KDE grid
        x_grid = linspace(lower_limit, upper_limit, 500);
        bandwidth = h * std(x_C2);
        [density, x_vals] = ksdensity(x_C2,x_grid,'Bandwidth', bandwidth);
        % Normalize
        density = density ./ max(density);
        % Scale
        density = density * violin_width;
        % Flat ends
        density(1) = end_width;
        density(end) = end_width;
        % Construct violin
        x_left = x0 - density;
        x_right = x0 + density;
        fill([x_left fliplr(x_right)],[x_vals fliplr(x_vals)],[0.7 0.7 0.7],'FaceAlpha',0.5,'EdgeColor',[0.4 0.4 0.4],'LineWidth',2);
    end

    % Plot C1 points
    spread_width = 0.20;
    unique_ids_C1 = unique(ids_C1);
    if numel(unique_ids_C1) == 1
        x_positions_C1 = 1;
    else
        x_positions_C1 = linspace(1-spread_width,1+spread_width,numel(unique_ids_C1));
    end

    for j = 1:numel(x_C1)
        pid = ids_C1(j);
        idx = find(unique_ids_C1 == pid);
        x_position = x_positions_C1(idx);
        % Patient color
        this_color = patient_colors(pid);
        scatter(x_position,x_C1(j),50,'d','MarkerFaceColor',this_color,'MarkerEdgeColor','k','LineWidth',1);
    end

    % Plot C2 points
    unique_ids_C2 = unique(string(ids_C2));
    unique_ids_C2 = sort(unique_ids_C2);
    if numel(unique_ids_C2) == 1
        x_positions_C2 = 2;
    else
        x_positions_C2 = linspace(2-spread_width,2+spread_width,numel(unique_ids_C2));
    end

    for j = 1:numel(x_C2)
        pid = ids_C2(j);
        idx = find(string(ids_C2) == unique_ids_C2(j));
        x_position = x_positions_C2(idx);
        scatter(x_position,x_C2(j),50,'d','MarkerFaceColor','k','MarkerEdgeColor','k','LineWidth',1);
    end

    % MEAN +/- SD
    groups = {x_C1,x_C2};
    for g = 1:2
        vals = groups{g};
        if isempty(vals)
            continue
        end
        % Mean
        mu = mean(vals);
        % Standard deviation
        if numel(vals) > 1
            sd = std(vals);
        else
            sd = 0;
        end
        % Vertical SD line
        plot([g g], [mu-sd mu+sd], 'k-','LineWidth',3);

        % SD caps
        cap_width = 0.05;
        plot([g-cap_width g+cap_width],[mu-sd mu-sd],'k-','LineWidth',2);
        plot([g-cap_width g+cap_width],[mu+sd mu+sd],'k-','LineWidth',2);

        % Mean
        mean_width = 0.075;
        plot([g-mean_width g+mean_width],[mu mu],'k-','LineWidth',4);
    end

    % Distributional overlap statistic
    x = x_C1(:);
    y = x_C2(:);
    
    pooled = [x; y];
    
    s = std(pooled);
    r = iqr(pooled)/1.34;
    bw = 0.9*min(s,r)*numel(pooled)^(-1/5);
    
    grid = linspace(min(pooled)-4*bw, max(pooled)+4*bw, 4096);
    
    f1 = ksdensity(x,grid,'Bandwidth',bw);
    f2 = ksdensity(y,grid,'Bandwidth',bw);
    
    eta = trapz(grid,min(f1,f2));
    
    text(0.31,0.98,sprintf('\\eta = %.3f',eta), ...
    'Units','normalized', ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','top', ...
    'FontName','Arial', ...
    'FontSize',baselinefont);

    % Axis labels
    xticks([1 2]);
    xticklabels({'Cohort 1','Cohort 2'});

    % Y label
    ylabel(config.(parameter).label,'FontName','Arial','FontSize',baselinefont,'Interpreter','tex');

    % Axis limits
    xlim([0.5 2.5]);
    if isfield(config.(parameter),'xlim')
        ylim(config.(parameter).xlim);
    end

    % Y ticks
    if isfield(config.(parameter),'ticks')
        yticks(config.(parameter).ticks);
    end

    % Formatting
    set(gca,'FontName','Arial','FontSize',baselinefont,'Box','on','LineWidth',1);
    set(gcf,'Color','w');
    hold off;

end

%% ------------------------------------------------------------------------ 
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
%  
%  Used to make violin plots in Figure 4 B, 4 E, and S4 B
%
%  Code Copyright (2026): Nicole Bruce and Amber M. Smith
%  Last updated: 13 December 2026
% -------------------------------------------------------------------------
