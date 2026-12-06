function [d,theta]=dynamical_parameters(Field,quanti) 
%   dynamical_parameters computes instantaneous dimension and instantaneous persistence using 
%   the dynamical systems method.
%
%   [d, theta] = dynamical_parameters(Field,quanti) applies the dynamical systems (DS) method 
%   based on extreme value theory to reconstruct the attractor and calculate the two dynamical 
%   parameters. The instantaneous dimension measures the local degrees of freedom, while the 
%   instantaneous persistence quantifies the mean residence time in phase space.
%
%   Inputs:
%       Field   - 3-D data matrix (lon/lat/time), allow the existence of the "NaN";
%       quanti  - Quantile threshold (e.g., 0.98).
%
%   Outputs:
%       d       - Time series of the instantaneous dimension (DSID).
%       theta   - Time series of the instantaneous persistence.
%
%   Example:
%       Assuming SSTA is sea surface temperature anomaly matrix
%       [d, theta] = dynamical_parameters(SSTA, 0.98);
%
%   References:
%   [1] Faranda, D., Messori, G., and Vannitsem, S.(2019). Attractor dimension of time-averaged 
%       climate observables: insights from a low-order ocean-atmosphere model, Tellus A, 71, 1554413.
%   [2] Messori, G., Caballero, R., and Faranda, D. (2017). A dynamical systems approach to 
%       studying midlatitude weather extremes, Geophysical Research Letters, 44, 3346~C3354.

for i=1:size(Field,3)
    % Apply the logarithm to the distances
    field0 = Field(:,:,i);
    distance = zeros(size(Field,3) ,1);
    for k=1:size(Field,3)  
        field=Field(:,:,k);
        distance(k)=sqrt(nansum(nansum(((field0-field).^2))));   % 'euclidean'
    end  
    logdista0 = -log(distance);
    
    thresh=quantile(logdista0, quanti);
    logdista=sort(logdista0,'MissingPlacement','first');   
    findidx=find(logdista> thresh,1);
    logextr=logdista(findidx:end-1);
    lambda=std(logextr);
    d1(i)=1/(lambda);
    
    theta(i)=extremal_Sueveges(logdista0,quanti);
    
     if mod(i,100)==0
       disp(i);
     end

end
d=d1';% Instantaneous dimension
theta=theta'; % Instantaneous persistence

end

function [theta]= extremal_Sueveges(Y,p)
u=quantile(Y, p);
q=1-p;
Li=find(Y>u);
Ti=diff(Li);
Si=Ti-1;
Nc=length(find(Si>0));
N=length(Ti);
theta=(sum(q.*Si)+N+Nc- sqrt( (sum(q.*Si) +N+Nc).^2 -8*Nc*sum(q.*Si)) )./(2*sum(q.*Si));
end
