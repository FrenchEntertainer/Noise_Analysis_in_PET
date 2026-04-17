%This is a script to process the data for the first part of the experiment concerning the PET
%noise analysis using bootstrap approaches.
%Aurelien Louis (aurelien.louis@polytechnique.org)

%------------Initialization, and reading of the data

%Set the various paths
path_Dahlbom ='N:\STTData\Aurelien\Experiment_sinograms_500\';
path_Buvat = 'N:\STTData\Aurelien\Experiment_sinograms_500_buvat\';
path_BuvatOriginal = 'N:\STTData\Aurelien\Experiment_sinograms_500_buvat_original\';
path_BuvatExtreme = 'N:\STTData\Aurelien\Experiment_sinograms_500_buvat_extreme';

%This variables refer to what we want to analyse in the data
load bins.mat;
nb_bar = 100;
row1 = 32;
row2 = 64;

[hist_sinoD,mean_sinoD,comptD,covariance_rowD,covariance_sampleD,sampleD] = data_processing_sino2(bins,nb_bar,path_Dahlbom,row1,row2);
[hist_sinoBM,mean_sinoBM,comptBM,covariance_rowBM,covariance_sampleBM,sampleBM] = data_processing_sino2(bins,nb_bar,path_Buvat,row1,row2);
[hist_sinoBO,mean_sinoBO,comptBO,covariance_rowBO,covariance_sampleBO,sampleBO] = data_processing_sino2(bins,nb_bar,path_BuvatOriginal,row1,row2);
[hist_sinoBE,mean_sinoBE,comptBE,covariance_rowBE,covariance_sampleBE,sampleBE] = data_processing_sino2(bins,nb_bar,path_BuvatExtreme,row1,row2);


%--------------First part of the analysis: distribution of sinogram bin values.

%The couple of methods we want to compare. The values can be 'Dahlbom',
%'OriginalBuvat', 'ModifiedBuvat', 'ExtremeBuvat'.
method2 = 'Dahlbom';
method1 = 'OriginalBuvat';

switch method1
    case 'Dahlbom'
        hist_sino1 = hist_sinoD;
        sample1 = sampleD;
    case 'OriginalBuvat'
        hist_sino1 = hist_sinoBO;
        sample1 = sampleBO;
    case 'ModifiedBuvat'
        hist_sino1 = hist_sinoBM;
        sample1 = sampleBM;
    case 'ExtremeBuvat'
        hist_sino1 = hist_sinoBE;
        sample1 = sampleBE;
end;

switch method2
    case 'Dahlbom'
        hist_sino2 = hist_sinoD;
        sample2 = sampleD;
    case 'OriginalBuvat'
        hist_sino2 = hist_sinoBO;
        sample2 = sampleBO;
    case 'ModifiedBuvat'
        hist_sino2 = hist_sinoBM;
        sample2 = sampleBM;
    case 'ExtremeBuvat'
        hist_sino2 = hist_sinoBE;
        sample2 = sampleBE;
end;
       
 hist_sino1 = hist_sinoBO;
 sample1 = corrected_sampleBO;
 
  hist_sino2 = hist_sinoD;
  sample2 = corrected_sampleD;
for i=1:length(bins(1,:))
    Y1 = hist_sino1(i,1,:);
    X1 = hist_sino1(i,2,:);
    Y2 = hist_sino2(i,1,:);
    X2 = hist_sino2(i,2,:);
    [Uval,pval] = WilcoxonTest(sample1(i,:),sample2(i,:),comptD);
    if pval<0.05
       disp(['Attention: pixel ' num2str(i) ' p-value ' num2str(pval) ' U-value ' num2str(Uval)]);
        figure;
        bar(X1(:),Y1(:)/comptD,0.8);
        hold on;
        bar(X2(:),Y2(:)/comptD,0.6,'r');
        title(['Bootstrap methods comparisons - Analysis of pixel distribution for pixel (' num2str(bins(1,i)) ' ' num2str(bins(2,i)) ' ' num2str(bins(3,i)) ')' ' --' num2str(i)]);
        legend(method1,method2);
    end;
end;


%------------------------Second part: covariance for different angles and within a central ROI
H=figure;
set(H,'Name',['Scaled covariance matrix for rows ' num2str(row1) ' and ' num2str(row2)]);
subplot(1,4,1);
imagesc(covariance_rowBM);
title('Modified Buvat');
%colorbar;
subplot(1,4,2);
imagesc(covariance_rowBO);
%colorbar;
title('Original Buvat');
subplot(1,4,3);
imagesc(covariance_rowBE);
%colorbar;
title('Extreme Buvat');
subplot(1,4,4);
imagesc(covariance_rowD);
%colorbar;
title('Dahlbom');

H=figure;
set(H,'Name',['Covariance matrix for rows ' num2str(row1) ' and ' num2str(row2)]);
subplot(1,4,1);
image(covariance_rowBM);
title('Modified Buvat');
%colorbar;
subplot(1,4,2);
image(covariance_rowBO);
title('Original Buvat');
%colorbar;
subplot(1,4,3);
image(covariance_rowBE);
title('Extreme Buvat');
%colorbar;
subplot(1,4,4);
image(covariance_rowD);
title('Dahlbom');
%colorbar;

for i=1:length(covariance_rowBM(1,:))
    for j=1:length(covariance_rowBM(:,1))
        correlation_rowBM(i,j)=covariance_rowBM(i,j)/sqrt(covariance_rowBM(i,i)*covariance_rowBM(j,j));
         correlation_rowD(i,j)=covariance_rowD(i,j)/sqrt(covariance_rowD(i,i)*covariance_rowD(j,j));
         correlation_rowBO(i,j)=covariance_rowBO(i,j)/sqrt(covariance_rowBO(i,i)*covariance_rowBO(j,j));
        correlation_rowBE(i,j)=covariance_rowBE(i,j)/sqrt(covariance_rowBE(i,i)*covariance_rowBE(j,j));
    end;
end;

H=figure;
set(H,'Name',['Scaled correlation matrix for rows ' num2str(row1) ' and ' num2str(row2)]);
subplot(1,4,1);
imagesc(correlation_rowBM);
title('Modified Buvat');
%colorbar;
subplot(1,4,2);
imagesc(correlation_rowBO);
title('Original Buvat');
%colorbar;
subplot(1,4,3);
imagesc(correlation_rowBE);
title('Extreme Buvat');
%colorbar;
subplot(1,4,4);
imagesc(correlation_rowD);
title('Dahlbom');
%colorbar;

%------------------
H=figure;
set(H,'Name','Scaled covariance matrix for central ROI');
subplot(1,4,1);
imagesc(covariance_sampleBM);
title('Modified Buvat');
%colorbar;
subplot(1,4,2);
imagesc(covariance_sampleBO);
title('Original Buvat');
%colorbar;
subplot(1,4,3);
imagesc(covariance_sampleBE);
title('Extreme Buvat');
%colorbar;
subplot(1,4,4);
imagesc(covariance_sampleD);
title('Dahlbom');
%colorbar;


H=figure;
set(H,'Name','Covariance matrix for central ROI');
subplot(1,4,1);
image(covariance_sampleBM);
title('Modified Buvat');
%colorbar;
subplot(1,4,2);
image(covariance_sampleBO);
title('Original Buvat');
%colorbar;
subplot(1,4,3);
image(covariance_sampleBE);
title('Extreme Buvat');
%colorbar;
subplot(1,4,4);
image(covariance_sampleD);
title('Dahlbom');
%colorbar;

for i=1:length(covariance_sampleBM(1,:))
    for j=1:length(covariance_sampleBM(:,1))
        correlation_sampleBM(i,j)=covariance_sampleBM(i,j)/sqrt(covariance_sampleBM(i,i)*covariance_sampleBM(j,j));
        correlation_sampleD(i,j)=covariance_sampleD(i,j)/sqrt(covariance_sampleD(i,i)*covariance_sampleD(j,j));
        correlation_sampleBO(i,j)=covariance_sampleBO(i,j)/sqrt(covariance_sampleBO(i,i)*covariance_sampleBO(j,j));
        correlation_sampleBE(i,j)=covariance_sampleBE(i,j)/sqrt(covariance_sampleBE(i,i)*covariance_sampleBE(j,j));
    end;
end;
H=figure;
set(H,'Name','Scaled correlation matrix for central ROI');
subplot(1,4,1);
imagesc(correlation_sampleBM);
title('Modified Buvat');
%colorbar;
subplot(1,4,2);
imagesc(correlation_sampleBO);
title('Original Buvat');
%colorbar;
subplot(1,4,3);
imagesc(correlation_sampleBE);
title('Extreme Buvat');
%colorbar;
subplot(1,4,4);
imagesc(correlation_sampleD);
title('Dahlbom');
%colorbar;
