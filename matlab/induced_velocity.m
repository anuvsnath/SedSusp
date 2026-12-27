function u = induced_velocity(x, F, l)
% Velocity at each particle due to point forces at all OTHER particles.
%   x : N-by-3 positions, F : 1-by-3 or N-by-3 forces (velocity units times 3*eps/4)
%   l : inertial length for the Oseen wake (omit or Inf for a Stokeslet)
% The self term is always excluded.
if nargin < 3, l = Inf; end
N = size(x,1);
if size(F,1) == 1, F = repmat(F, N, 1); end
u = zeros(N,3);
for i = 1:N
    d = x(i,:) - x;                      % N-by-3
    r = sqrt(sum(d.^2, 2));
    r(i) = Inf;  d(i,:) = 0;
    n = d ./ r;
    nF = sum(n .* F, 2);
    if isinf(l)
        v = (F + n .* nF) ./ r;
    else
        % Oseenlet, wake behind a particle falling along -z
        eta = (r + (-d(:,3))) / (2*l);
        eta(i) = 1;
        E = exp(-eta);
        g = ones(N,1) - eta/2;           % limit of (1-E)/eta
        k = eta > 1e-8;
        g(k) = -expm1(-eta(k)) ./ eta(k);
        Fmag = sqrt(sum(F.^2, 2));
        v = (F .* E + Fmag .* n .* (g .* (1 - d(:,3)./r) - E)) ./ r;
        v(i,:) = 0;
    end
    u(i,:) = sum(v, 1);
end
end
