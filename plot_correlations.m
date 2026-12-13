function plot_correlations(df,predictor,response,patient_colors, config,baselinefont,location)
% Bruce et al. "Individualized Host-Pathogen Interactions Driving Heterogeneous Viral Shedding and CD8+ T cell Control of Influenza Virus Infection"
% Used for plotting correlation plots in Figure 1 C-D, Figure 4 F, and Figure S2

    % Extract IDs
    id = df.id;

    % Log transform data
    xdata=df.(predictor);
    if config.(predictor).log == true
        xdata=log10(df.(predictor));
    end
    ydata=df.(response);
    if config.(response).log == true
        ydata=log10(df.(response));
    end
    
    % Filter NaNs
    valid = ~isnan(xdata) & ~isnan(ydata);
    xdata = xdata(valid);
    ydata = ydata(valid);
    id = id(valid);

    % Create vector of color data
    color = zeros(numel(xdata),3);
    for n = 1:numel(xdata)
        color(n,:) = patient_colors(id(n));
    end
      
    % Plot points
    hold on
    scatter(xdata,ydata,50, color,'filled')
    
    % Fit and plot regression line
    coeffs = polyfit(xdata, ydata, 1);
    x_fit = linspace(min(xdata), max(xdata), 100);
    y_fit = polyval(coeffs, x_fit);
    plot(x_fit, y_fit, 'k--', 'LineWidth', 2);

    % Find correlation stats
    R = corrcoef(xdata, ydata);
    r = R(1,2);

    % Set axes and labels
    xlabel(config.(predictor).label, 'FontName','arial','FontSize',baselinefont);
    xlim(config.(predictor).xlim)
    xticks(config.(predictor).ticks);
    
    ylabel(config.(response).label,'FontName','arial','FontSize',baselinefont);
    ylim(config.(response).xlim)
    yticks(config.(response).ticks);
    
    set(gca,'FontSize', baselinefont)
    
    % text(0.95, 0.07, ...
    %     sprintf('r = %.2f\nR^2 = %.2f\n%s', r, r^2), ...
    %     'Units','normalized','FontSize',baselinefont,'HorizontalAlignment','right');
    if nargin > 6
        text(0.05, 0.95,sprintf('r = %.2f\nR^2 = %.2f\n%s', r, r^2),'Units','normalized','FontSize',baselinefont,'HorizontalAlignment','left','VerticalAlignment','top');
    else
        text(0.95, 0.07,sprintf('r = %.2f\nR^2 = %.2f\n%s', r, r^2),'Units','normalized','FontSize',baselinefont,'HorizontalAlignment','right');
    end
        
    set(gca, 'TickDir', 'out')
    box on;
    hold off;

end