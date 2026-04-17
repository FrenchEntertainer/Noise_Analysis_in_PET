%This is a script to process the data for the first part of the experiment concerning the PET
%noise analysis using bootstrap approaches.
%Aurelien Louis (aurelien.louis@polytechnique.org

%------------Initialization, and reading of the data

path_Dahlbom ='N:\STTData\Aurelien\Experiment_sinograms_500\';
path_Buvat = 'N:\STTData\Aurelien\Experiment_sinograms_500_buvat\';
path_BuvatOriginal = 'N:\STTData\Aurelien\Experiment_sinograms_500_buvat_original\';
path_BuvatExtreme = 'N:\STTData\Aurelien\Experiment_sinograms_500_buvat_extreme';

%This variables refer to what we want to analyse in the data
load bins.mat;
nb_bar = 100;
row1 = 32;
row2 = 64;

%Process the data
[hist_sino,mean_sino,compt,covariance_row,covariance_sample,sample] = data_processing_sino(bins,nb_bar,path_Buvat,row1,row2);

%--------------First part of the analysis: distribution of sinogram bin values.
for i=1:length(bins(1,:))
    Y = hist_sino(i,1,:);
    X = hist_sino(i,2,:);
    M=max([floor(X(1)) 0]):ceil(X(length(X)));
    N = poisspdf(M,mean_sino(i));
    edges = X(1:length(X)-1)+diff(X)/2;
    NC = poisscdf(edges,mean_sino(i));
    P = diff(NC);
    [chival,pval] = chi2Test(Y,P,compt);
    if pval<=0.05
        disp(['Attention: pixel ' num2str(i) ' p-value ' num2str(pval)]);
        figure;
        bar(X(:),Y(:)/compt,1);
        hold on;
        plot(M,N,'+r');
        title(['BuvatModified - Analysis of pixel distribution for pixel (' num2str(bins(1,i)) ' ' num2str(bins(2,i)) ' ' num2str(bins(3,i)) ')' ' --' num2str(i)]);
    end;
end;

%Second part: covariance for different angles and within a central ROI
H=figure;
set(H,'Name',['Scaled covariance matrix for rows ' num2str(row1) ' and ' num2str(row2)]);
imagesc(covariance_row);
title('Are two rows (specific angles) non-correlated?'); 

for i=1:length(covariance_rowBM(1,:))
    for j=1:length(covariance_rowBM(:,1))
        correlation_row(i,j)=covariance_row(i,j)/sqrt(covariance_row(i,i)*covariance_row(j,j));
        correlation_sample(i,j)=covariance_sample(i,j)/sqrt(covariance_sample(i,i)*covariance_sample(j,j));
    end;
end;

H=figure;
set(H,'Name',['Scaled correlation matrix for rows ' num2str(row1) ' and ' num2str(row2)]);
imagesc(correlation_row);
title('Are two rows (specific angles) non-correlated?'); 

H=figure;
set(H,'Name','Scaled covariance matrix in a central ROI');
imagesc(covariance_sample);
title('Are pixel values for a central sample non-correlated?');

H=figure;
set(H,'Name','Scaled correlation matrix in a central ROI');
imagesc(covariance_sample);
title('Are pixel values for a central sample non-correlated?');
