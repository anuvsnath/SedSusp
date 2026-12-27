function a = advective_correction(x, F, w)
% (w . grad) u at each particle, u = Stokeslet sum from all other particles.
N = size(x,1);
a = zeros(N,3);
for i = 1:N
    d = x(i,:) - x;
    r = sqrt(sum(d.^2, 2));  r(i) = Inf;  d(i,:) = 0;
    n = d ./ r;
    nF = n * F';
    nw = n * w(i,:)';
    t = -nw .* F + (F * w(i,:)') .* n + nF .* w(i,:) - 3 * nF .* nw .* n;
    a(i,:) = sum(t ./ r.^2, 1);
end
end
