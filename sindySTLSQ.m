function Xi = sindySTLSQ(Theta, y, lambda, nIter)
% sindySTLSQ
%   Sequential threshold least-squares with ridge-regularized regression.

    if nargin < 4, nIter = 10; end

    % Ensure y is 2D
    if isvector(y)
        y = y(:);  % (N x 1)
    end

    % drop NaN/Inf rows (across Theta and all columns of y)
    mask = all(isfinite(Theta),2) & all(isfinite(y),2);
    Th0  = Theta(mask,:);
    y0   = y(mask,:);

    % normalize columns for scale-invariant thresholding.
    colNorm = sqrt(sum(Th0.^2,1)) + 1e-12;
    Th = Th0 ./ colNorm;
    gamma = 1e-6;

    % initial ridge regression
    Xi = ridge_ls(Th, y0, gamma);

    % STLSQ per output column
    for it = 1:nIter
        for j = 1:size(y0,2)
            small = abs(Xi(:,j)) < lambda;

            Xi(small,j) = 0;

            big = ~small;
            if any(big)
                Xi(big,j) = ridge_ls(Th(:,big), y0(:,j), gamma);
            end
        end
    end

    % Transform coefficients back to the original feature scale.
    Xi = Xi ./ colNorm';
end
