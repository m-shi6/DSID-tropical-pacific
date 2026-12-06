function [t,ttest] = MovingT_Tset(data,step)
%   [t, ttest] = MovingT_Tset(data, step) calculates the moving t-statistics 
%   to identify the significant change-point. 
%
%   Inputs:
%       data - 1D time series vector to be analyzed (e.g., annually averaged DSID).
%       step - Window length for both the preceding and succeeding subsequences 
%              (i.e., n1 = n2 = step).
%
%   Outputs:
%       t     - Array of the same length as 'data' containing the t-statistics. 
%               The first and last 'step' elements are padded with NaN due to 
%               insufficient data for the windows.
%       ttest - The critical t-value threshold for the significance test 
%               (two-sided alpha = 0.01, i.e., tinv(0.995, n1+n2-2)).
%
%   Notes:
%       - A change-point is identified where the absolute value of 't' reaches 
%         its maximum and exceeds 'ttest'.
%
%   Reference:
%       [1]Fu, C., and Wang, Q.(1992).The definition and detection of the abrupt climatic change, 
%          Chin. J. Atmos. Sci., 16, 482¨C493.
%       [2]Xiao, D., and Li, J.(2007).Spatial and temporal characteristics of the decadal abrupt 
%          changes of global atmosphere-ocean system in the 1970s, J. Geophys. Res., 112, D24S22.
%------------------------------------------------------------------------------------------------%

v = step+step-2;         % degreee of freedom
ttest = tinv(0.995,v);   % sinnificant level  alpha=0.01; 
len1 = step;
len2 = step;
length_1 = length(data);
t = nan(length_1,1);

for i = step+1: length_1 - step+1   
    n1 = data(i-step:i-1);
    n2 = data(i:i+step-1);
    mean1 = mean(n1);
    mean2 = mean(n2);
    c = (len1+len2)/(len1*len2);
    var1 = 1/len1*sum((n1 - mean1).^2);
    var2 = 1/len2*sum((n2 - mean2).^2);
    delta1 = (len1-1)*var1 + (len2-1)*var2;
    delta = delta1/(len1 + len2 - 2);
    t(i) = (mean2 - mean1)/sqrt(delta*c);
end
end
