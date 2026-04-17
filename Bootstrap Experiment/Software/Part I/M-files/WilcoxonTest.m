function [Uval,pval] = WilcoxonTest(sample1,sample2,compt)
% This function takes 2 samples and tests the null hypothesis "The two
% samples follow the same distribution", using the Wilcoxon procedure (also known as Mann-Whitney test).
% It returns the value of the statistics of interest, as well as the
% p-value of the sample.

    X = [sample1 sample2];
    [Xs,I] = sort(X);
    R(I) = 1:length(I);
    Uval = sum(R(1:compt));
    Uval = min([Uval compt*(2*compt+1)-Uval]);
    pval = 2*normcdf(Uval,compt*(2*compt+1)/2,sqrt(compt^2*(2*compt+1)/12));