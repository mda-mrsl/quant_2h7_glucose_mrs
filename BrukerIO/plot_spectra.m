function plot_spectra(fig, specs, freq_ax, fitted_specs)
%{
    July 24, 2025
-   Mostly copied from recon_mrs.m 
-   Make a montage of all the spectra that we have
%}

    % Make montage of spectra
    % ntp = length(taxis);
    [ntp, ~] = size(specs);
    % specs = abs(specs); % <--- Comment if you want the complex spectra !!!
    specs = specs / max( real(specs), [], 'all');
    
    if nargin > 3
        fitted_specs = abs(fitted_specs);
        fitted_specs = fitted_specs / max( real(fitted_specs), [], 'all');
    end

    layout_1 = ceil( sqrt(ntp) ); 
    layout_2 = ceil( ntp/layout_1 );
    tiledlayout(fig, layout_1,layout_2, 'TileSpacing','tight','Padding','none');
    fontsize = 10*8/layout_1;
    for r = 1:ntp
        nexttile;
        plot(freq_ax, real( specs(r,:) ), 'k-');
        if nargin > 3
            hold on; 
            plot(freq_ax, real(fitted_specs(r,:)), 'r-');
            hold off; 
        end
        ax = gca;
        ylim([0,1]);
        xlim([freq_ax(1),freq_ax(end)]);
        xlim([-2,12]);
        ax.XTick = [];
        ax.YTick = [];
        set(ax, 'xdir', 'reverse');
        % time_note = sprintf('t = %.2f min', taxis(r));
        % time_note = text(9,0.2, time_note, 'FontSize',fontsize, 'FontWeight','bold');
        % time_note.Rotation = 90;
        
    end

end