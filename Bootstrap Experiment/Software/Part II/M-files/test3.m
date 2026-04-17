%This is a script to process the data for the first part of the experiment concerning the PET
%noise analysis using bootstrap approaches.
%Aurelien Louis (aurelien.louis@polytechnique.org

%------------Initialization, and reading of the data

%Set the various paths
path_FBP ='N:\STTData\Aurelien\Experiment_imFBP_500\';
path_FBPFilter = 'E:\Bootstrap_experiment\Experiment_imFBPFilter_500';
path_OSEM = 'N:\STTData\Aurelien\Experiment_imOSEM_500\';
path_OSEMC = 'E:\Bootstrap_experiment\Experiment_imOSEMConv_500';
path_MAP = 'E:\Bootstrap_experiment\Experiement_imMAP_500';

path_FBP_mouse = 'N:\STTData\Aurelien\Experiment_imFBP_500_mouse\1';
path_FBPFilter_mouse = 'N:\STTData\Aurelien\Experiment_imFBPFilter_500_mouse\1';
path_OSEM_mouse = 'N:\STTData\Aurelien\Experiment_imOSEM_500_mouse\1';
path_OSEMC_mouse = 'N:\STTData\Aurelien\Experiment_imOSEMConv_500_mouse';

%This variables refer to what we want to analyse in the data
load bins_image.mat;
nb_bar = 100;
row1 = 32;
row2 = 64;

[hist_pixels, mean_pixels,sample_pixels,compt,variance_trans_im,mean_trans_im,variance_ax_im,mean_ax_im,...
    variance_cor_im,mean_cor_im,covariance_ROI,mean_ROI,co1,co2] =  data_processing_im(bins_image,nb_bar,path_FBP_mouse);

H=figure;
set(H,'Name','Sagittal section - OSEM');
colormap('gray');
subplot(1,3,1);
imagesc(mean_trans_im);
title('Mean');
axis off;
subplot(1,3,2);
imagesc(variance_trans_im);
title('Variance');
axis off;
subplot(1,3,3);
imagesc(mean_trans_im./sqrt(variance_trans_im));
title('Mean/SD');
axis off;

H = figure;
set(H,'Name','Axial section - OSEM');
colormap('gray');
subplot(1,3,1);
imagesc(mean_ax_im);
title('Mean');
axis off;
subplot(1,3,2);
imagesc(variance_ax_im);
title('Variance');
axis off;
subplot(1,3,3);
image(mean_ax_im./sqrt(variance_ax_im));
title('Mean/SD');
axis off;

H = figure;
set(H,'Name','Coronal section - OSEM');
colormap('gray');
subplot(1,3,1);
imagesc(mean_cor_im);
title('Mean');
axis off;
subplot(1,3,2);
imagesc(variance_cor_im);
title('Variance');
axis off;
subplot(1,3,3);
image(mean_cor_im./sqrt(variance_cor_im));
title('Mean/SD');
axis off;



%--------------First part of the analysis: distribution of sinogram bin values.

var_pixels = var(sample_pixels,0,2);
n=0;
distribution='Gamma';

for i=1:length(bins_image(1,:))
    Y = hist_pixels(i,1,:);
    X = hist_pixels(i,2,:);
    X=squeeze(X);
    Y=squeeze(Y);
    edges = X(1:end-1)+diff(X)/2;
    switch distribution
        case 'Normal'
            NC = normcdf(edges,mean_pixels(i),sqrt(var_pixels(i)));
        case 'LogNormal'
            NC = logncdf(edges,log(mean_pixels(i)/sqrt(var_pixels(i)/(mean_pixels(i))^2+1)),...
                sqrt(log(var_pixels(i)/(mean_pixels(i))^2+1)));
        case 'Gamma'
            if (var_pixels(i)==0)&&(mean_pixels(i)==0)
                NC = repmat(NaN,size(edges));
            else
                NC = gamcdf(edges,mean_pixels(i)^2/var_pixels(i),var_pixels(i)/mean_pixels(i));
            end;
        case 'Rayleigh'
            NC = raylcdf(edges,sqrt(2/pi)*mean_pixels(i));
        case 'Exponential'
            NC = expcdf(edges,mean_pixels(i)^-1);
    end;
    P = diff(NC);
    [chival,pval] = chi2Test(Y,P,compt,2);
    if pval<0.05
        n=n+1
%         disp(['Attention: pixel ' num2str(i) ' p-value ' num2str(pval)]);
%         figure;
%         bar(X(:),Y(:)/compt,1);
%         hold on;
%         X2 = X(2:end-1);
%         plot(X2(:),P(:),'+r');
%         title(['OSEM - Analysis of pixel distribution for pixel (' num2str(bins_image(1,i)) ' ' num2str(bins_image(2,i)) ' ' num2str(bins_image(3,i)) ')' ' --' num2str(i)]);
    end;
end;
%---------------------------Nouveau test---------------------------


var_pixels = var(sample_pixels,0,2);

% n_gamm=0;
% n_lognorm = 0;
% n_norm = 0;
% n_rayl = 0;
% n_exp = 0;

n = zeros(1,5);

for i=1:length(bins_image(1,:))
    Y = hist_pixels(i,1,:);
    X = hist_pixels(i,2,:);
    X=squeeze(X);
    Y=squeeze(Y);
    edges = X(1:end-1)+diff(X)/2;
    NCnorm = normcdf(edges,mean_pixels(i),sqrt(var_pixels(i)));
    NClognorm = logncdf(edges,log(mean_pixels(i)/sqrt(var_pixels(i)/(mean_pixels(i))^2+1)),...
        sqrt(log(var_pixels(i)/(mean_pixels(i))^2+1)));
    NCgamm = gamcdf(edges,mean_pixels(i)^2/var_pixels(i),var_pixels(i)/mean_pixels(i));
   NCrayl = raylcdf(edges,sqrt(2/pi)*mean_pixels(i));
   NCexp = expcdf(edges,mean_pixels(i)^-1);
    Pnorm = diff(NCnorm);
    Plognorm = diff(NClognorm);
    Pgamm = diff(NCgamm);
    Prayl = diff(NCrayl);
    Pexp = diff(NCexp);
    
    [chival_norm,pval_norm] = chi2Test(Y,Pnorm,compt,2);
    [chival_lognorm,pval_lognorm] = chi2Test(Y,Plognorm,compt,2);
    [chival_gamm,pval_gamm] = chi2Test(Y,Pgamm,compt,2);
    [chival_rayl,pval_rayl] = chi2Test(Y,Prayl,compt,2);
    [chival_exp,pval_exp] = chi2Test(Y,Pexp,compt,2);
     
    pval = [pval_norm pval_lognorm pval_gamm pval_rayl pval_exp];
    %chival = [chival_norm chival_lognorm chival_gamm chival_rayl chival_exp];
    if (pval==[1 1 1 1 1])
    else
        [ma j] = max(pval);
        n(j) = n(j)+1;
    end;
    
    
end;

%------------------------Second part: ROI mean distribution
clear X Y X2 ;
distribution = 'Normal';
ROIvar=var(mean_ROI);
ROImean = mean(mean_ROI);
[Y,X] = hist(mean_ROI,nb_bar);
edges = X(1:end-1)+diff(X)/2;
 switch distribution
        case 'Normal'
            NC = normcdf(edges,ROImean,sqrt(ROIvar));
        case 'LogNormal'
            NC = logncdf(edges,log(ROImean/sqrt(ROIvar/(ROImean)^2+1)),...
                sqrt(log(ROIvar/(ROImean)^2+1)));
        case 'Gamma'
            if (ROIvar==0)&&(ROImean==0)
                NC = repmat(NaN,size(edges));
            else
                NC = gamcdf(edges,ROImean^2/ROIvar,ROIvar/ROImean);
            end;
        case 'Rayleigh'
            NC = raylcdf(edges,sqrt(2/pi)*ROImean);
        case 'Exponential'
            NC = expcdf(edges,ROImean^-1);
 end;
P = diff(NC);
[chival,pval] = chi2Test(Y,P,compt,2)
figure;
bar(X(:),Y(:)/compt,1);
hold on;
X2 = X(2:end-1);
plot(X2(:),P(:),'+r');
title('ROI mean value: comparison with a Gaussian distribution');



%------------------------Third part: covariance for different angles and within a central ROI

for i=1:length(covariance_ROI(1,:))
    for j=1:length(covariance_ROI(:,1))
        correlation_ROI(i,j)=covariance_ROI(i,j)/sqrt(covariance_ROI(i,i)*covariance_ROI(j,j));
    end;
end;

figure;
subplot(1,2,1);
imagesc(covariance_ROI);
title('Scaled covariance matrix');
%colorbar;
subplot(1,2,2);
imagesc(correlation_ROI);
%colorbar;
title('Scaled correlation matrix');
figure;
imagesc(co2);
title('Scaled correlation image - FBP');

%------------------------Fourth part: Covariance for a pixel relatively to sinogram bins
clear hist_pixels compt variance_trans_im mean_trans_im variance_ax_im mean_ax_im covariance_ROI co correlation_ROI;
path_Dahlbom ='N:\STTData\Aurelien\Experiment_sinograms_500\';
[cov_im_sino] = covariance_image_sinogram(sample_pixels(481:481,:),mean_pixels(481:481),path_Dahlbom,bins_image(:,481:481));



