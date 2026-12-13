function plot_violin(df, parameter, color, config,h,baselinefont)

%% ------------------------------------------------------------------------ 
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
%  
%  Used to make violin plots in Figure 1B, 2 A-C, and S3
%
%  Code Copyright (2026): Nicole Bruce and Amber M. Smith
%  Last updated: 13 December 2026
% -------------------------------------------------------------------------

    % Exclude selected individuals for specific parameters
    if strcmp(parameter,'sigma')
        exclude_ids = [110 207 302 307 312];
    elseif strcmp(parameter,'Ksigma')
        exclude_ids = [110 207 302 307 312];
    elseif strcmp(parameter,'dr')
        exclude_ids = [110 207 302 307 312];
    else
        exclude_ids = [];
    end
    
    keep = ~ismember(df.id, exclude_ids);

    df = df(keep,:);
    color = color(keep,:);

    % Extract ids
    numVolunteers = numel(df.id);

    % Fix y-value per patient
    y_positions = linspace(0.1, 0.95, numVolunteers);
    pid_y = containers.Map(num2cell(df.id), num2cell(y_positions));

    % Extract and log transform data
    x_data = df.(parameter);
    
    if config.(parameter).log == true
        x_data = log10(x_data);
    end


    % KDE setup
    bandwidth = h * std(x_data);
    x_min = min(x_data) - 3 * bandwidth;
    x_max = max(x_data) + 3 * bandwidth;
    x_grid = linspace(x_min, x_max, 500);
    [density, x_vals] = ksdensity(x_data, x_grid, 'Bandwidth', bandwidth);
    density = density / max(density);

    % % Create figure
    hold on;

    % Plot density
    fill([x_vals, fliplr(x_vals)], [zeros(size(density)), fliplr(density)], ...
        [0.7 0.7 0.7], 'FaceAlpha', 0.5, 'EdgeColor', [0.4 0.4 0.4], 'LineWidth', 2);

    % Plot patient points
    for j = 1:numVolunteers
        id = df.id(j);
        
        % Get y val and xdata for this patient
        y_val = pid_y(id);
        patient_data = x_data(j);

        scatter(patient_data, y_val, 150, 'MarkerFaceColor', color(j,:), ...
            'MarkerEdgeColor', 'k', 'LineWidth', 2);


    end

    % Set axes and labels
    xticks(config.(parameter).ticks);
    xlim(config.(parameter).xlim);
    xlabel(config.(parameter).label, 'FontName','arial','FontSize',baselinefont);
    set(gca, 'YTick', [],'YLim',[0 1.2],'TickLength', [0 0], 'FontName','arial','FontSize',baselinefont);
  
    box on;
    hold off;


end

%% ------------------------------------------------------------------------ 
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
%  
%  Used to make violin plots in Figure 1B, 2 A-C, and S3
%
%  Code Copyright (2026): Nicole Bruce and Amber M. Smith
%  Last updated: 13 December 2026
% -------------------------------------------------------------------------