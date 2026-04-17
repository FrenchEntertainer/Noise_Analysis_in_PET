function [hist_sino, mean_sino, compt,covariance_row,covariance_sample,tmp] = data_processing_sino(bins,nb_bar,path,row1,row2)
% This function reads sinogram files in a given directory, and prepares
% different figures of merit for further analysis. For each sinogram bin,
% the coordinates of which are given in bins, it computes a histogram of values (hist_sino);
% the sample of values (tmp); the mean of the distribution (mean_sino). It computes also, 
% for row row1 and row2 in the sinograms, as well as for a central ROI, the covariance matrixes 
% (covariance_row and covariance_sample).
% Aurelien Louis (aurelien.louis@polytechnique.org).

D=dir(path);
compt=0;
cd(path);
for j=1:length(bins(1,:))
    mean_sino(j) = 0;
end;
for i=3:size(D)
    file_name = D(i).name;
    [aux1,aux2,ext,aux3]=fileparts(file_name);
    if (strcmp(ext,'.hdr'))
        compt = compt+1;
        disp(D(i).name);
        %This is a slightly modified version of David Schottlander's
        %routine to read Concorde's images (readConcordeHdr). It computes 
        % the sinogram volume for the segment 0.
        [im,imA,imB] = readConcordeHdrSin(file_name);
        for j=1:length(bins(1,:))
            tmp(j,compt) = round(im(bins(1,j),bins(2,j),bins(3,j)));
            mean_sino(j) = mean_sino(j)+tmp(j,compt);
        end;
        X(:,compt) = [im(:,row1,35)' im(:,row2,35)'];
        aux = im(30:60,30:60,35);
        Y(:,compt)=aux(:);
    end;
end;
for i=1:length(bins(1,:))
        [hist_sino(i,1,:),hist_sino(i,2,:)] = hist(tmp(i,:),nb_bar); 
end;
mean_sino = mean_sino/compt;
covariance_row = cov(X');
covariance_sample = cov(Y');
cd('C:\MATLAB7\work');