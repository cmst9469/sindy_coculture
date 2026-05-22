function x = ridge_ls(A, b, gamma)
% ridge_ls
%   Solves the ridge-regularized least-squares problem:
%   min ||Ax-b||^2 + gamma||x||^2

    x = (A'*A + gamma*eye(size(A,2))) \ (A'*b);
end
