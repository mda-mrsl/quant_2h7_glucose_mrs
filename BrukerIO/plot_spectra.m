function plot_spectra(fig, specs, freq_ax, fitted_specs, taxis)
%{
    July 24, 2025
-   Mostly copied from recon_mrs.m 
-   Make a montage of all the spectra that we have

- In BrukerIO. THIS ONE IS THE STANDARD
%}

    % Make montage of spectra
    [ntp, ~] = size(specs); 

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
        ylim([0,max(specs,[],'all')]);
        xlim([freq_ax(1),freq_ax(end)]);
        ax.XTick = [];
        ax.YTick = [];
        set(ax, 'xdir', 'reverse');
        if nargin > 4
            time_note = sprintf('t = %.2f min', taxis(r));
            time_note = text(9,0.2, time_note, 'FontSize',fontsize, 'FontWeight','bold');
            time_note.Rotation = 90;
        end
    end
    drawnow;

end