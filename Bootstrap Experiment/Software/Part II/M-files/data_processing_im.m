function [hist_pixels, mean_pixels,sample_pixels,compt,variance_trans_im,mean_trans_im,variance_ax_im,mean_ax_im,variance_cor_im,mean_cor_im,covariance_ROI,mean_ROI,co1,z2] ...
    = data_processing_im(bins,nb_bar,path)
% This function reads sinogram files in a given directory, and prepares
% different figures of merit for further analysis. For each sinogram bin,
% the coordinates of which are given in bins, it computes a histogram of values (hist_sino);
% the sample of values (tmp); the mean of the distribution (mean_sino). It
% computes also, 
% for row row1 and row2 in the sinograms, as well as for a central ROI, the covariance matrixes 
% (covariance_row and covariance_sample).
% Aurelien Louis (aurelien.louis@polytechnique.org).

D=dir(path);
compt=0;
cd(path);

mean_pixels = zeros(length(bins(1,:)));

for i=3:size(D)
    file_name = D(i).name;
    [a,b,ext,c]=fileparts(file_name);
    if (strcmp(ext,'.hdr'))
        compt = compt+1;
        [im,imA,imB] = readConcordeHdr(file_name);
        for j=1:length(bins(1,:))
            sample_pixels(j,compt) = im(bins(1,j),bins(2,j),bins(3,j));
        end;
        ax_slice(:,:,compt) = im(:,:,47);
        trans_slice(:,:,compt) = im(64,:,:);
        cor_slice(:,:,compt) = im(:,64,:);
        aux(:,:,compt) = im(50:80,50:80,47);
        aux2(:,:,compt) = im(:,:,47);
    end;
end;
for i=1:length(bins(1,:))
        [hist_pixels(i,1,:),hist_pixels(i,2,:)] = hist(sample_pixels(i,:),nb_bar); 
end;

mean_pixels = mean(sample_pixels,2);
mean_trans_im = mean(trans_slice,3);
mean_ax_im = mean(ax_slice,3);
mean_cor_im = mean(cor_slice,3);

variance_ax_im = var(ax_slice,0,3);
variance_trans_im = var(trans_slice,0,3);
variance_cor_im = var(cor_slice,0,3);

covariance_ROI = cov(reshape(aux,31*31,compt)');
mean_ROI = mean(mean(aux,1),2);

for i=1:length(aux2(:,1,1))
    for j = 1:length(aux2(1,:,1))
        z1 = cov(reshape(aux2(i,j,:),1,compt),reshape(aux2(64,64,:),1,compt));
        z2(i,j) = corr(squeeze(aux2(i,j,:)),squeeze(aux2(64,64,:)));
        co1(i,j) = z1(1,2);
    end;
end;


cd('C:\MATLAB7\work');