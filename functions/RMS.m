function [res] = RMS(X, Xhat)
%RMSE calculates RMSE between X and Xhat
    % X:     true position
    %   array of scalars or vectors
    % Xhat:  Estimate of position
    %   array of scalars or vectors
arguments (Input)
    X
    Xhat
end

arguments (Output)
    res
end

    E = X-Xhat;
    res = sqrt(1/size(E,2)*sum(sqrt(sum(E.^2))));

end