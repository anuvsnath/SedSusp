function M = mobility_matrix(x, kernel)
% 3N-by-3N mobility matrix, lengths in particle radii (contact at r = 2).
%   kernel: 'rpy' (default, positive definite) or 'stokeslet'
if nargin < 2, kernel = 'rpy'; end
N = size(x,1);
M = eye(3*N);
for i = 1:N-1
    for j = i+1:N
        d = x(i,:) - x(j,:);  r = norm(d);  P = (d'*d)/r^2;
        if strcmp(kernel, 'stokeslet')
            B = 0.75/r*(eye(3) + P);
        elseif r >= 2
            B = 0.75/r*(eye(3) + P) + 0.5/r^3*(eye(3) - 3*P);
        else
            B = (1 - 9*r/32)*eye(3) + 3*r/32*P;
        end
        a = 3*i-2:3*i;  b = 3*j-2:3*j;
        M(a,b) = B;  M(b,a) = B;
    end
end
end
