function [chiVal,pVal] = chi2Test(hist,prob,compt,freedom)
    tmp1 = ((hist(2:(length(hist)-1))-prob*compt).^2)./(prob*compt);
    chiVal = sum(tmp1(isfinite(tmp1)));
    pVal = 1-chi2cdf(chiVal,length(isfinite(tmp1))-(freedom+1));
    