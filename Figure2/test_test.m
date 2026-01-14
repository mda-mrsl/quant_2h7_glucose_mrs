close all;
clear;
clc;

figure2;


%% Demonstrate what the spectral fitting is doing
r2s = 1;
% r2s = 2.983;
beta_frac = 0;
x = [0, r2s,4.7, 1,0];
ampl = [1,2];
[~, ind_peaks] = single_spec(x, ampl, ppm_ax);

figure('Position',[200, 538, 667, 298]);
fontsize = 12;
% plot(ppm_ax, ind_peaks(1,:)*sf_d7g, 'g-');
plot(ppm_ax, ind_peaks(1,:), 'g-', 'DisplayName','Four Lorentzian Basis Shape');
hold on;
% plot(ppm_ax, ind_peaks(2,:)*sf_hdo, 'b-');
plot(ppm_ax, ind_peaks(2,:), 'b-', 'DisplayName','Single Lorentzian Shape');
hold off;
set(gca, 'XDir','reverse');
xlabel('PPM', 'FontSize',15);
xlim([0,10]);
grid on;
legend('FontSize',fontsize, 'Location','NorthWest');

d7g_auc = sum(ind_peaks(1,:));
hdo_auc = sum(ind_peaks(2,:));

fprintf('Glc. AUC: %.2f\nHDO  AUC: %.2f\nRatio: %.2f\n', d7g_auc, hdo_auc, d7g_auc/hdo_auc);


%% Fit a linear model to get m, which depends on [NA]
% [Glc] = (1/7) * ([NA]/{NA}) * (SF_hdo/SF_glc) * {Glc}
% Glc_AUC = 7 * {NA} * (SF_glc/SF_hdo) * [Glc]  * (1/[NA])

x = concs * 7 * hdos(1) * (sf_d7g / sf_hdo);
y = d7gs;
lin_mod = fitlm(x,y, 'Intercept',true);
na = 1 / lin_mod.Coefficients{end,1};
inter = lin_mod.Coefficients{1,1};

figure('Name','Linear Fit for [NA]', 'Position',[471, 71, 393, 380]);
tiledlayout(1,1, 'TileSpacing','tight', 'Padding','tight');
nexttile;
fontsize = 15;
hold on;
plot(concs, d7gs,'k.-', 'LineWidth',1.25, 'MarkerSize',20, 'DisplayName','Measured');
plot(concs, (1/na)*x+inter, 'r-', 'DisplayName','Linear Fit');
hold off;
xlabel('Measured [Glc] (mM)', 'FontSize',fontsize);
ylabel('Glc Signal AUC', 'FontSize',fontsize);
legend('FontSize',fontsize, 'Location','SouthEast');
grid on;
axis square;
na_annotation = sprintf('[NA] = %.1f mM\nAbund: %.4f %%', na, na/55.5/2/10);
text(0.05,0.75,na_annotation, 'FontSize',fontsize, 'Units','normalized');