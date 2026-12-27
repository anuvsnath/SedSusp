% Mobility inversion with particle inertia (lengths in particle radii).
addpath(fileparts(fileparts(mfilename('fullpath'))));
rand('seed', 1);
N = 50;  St = 1;  dt = 0.05;  T = 20;
F0rep = 5;  alpha = 227;

x = zeros(0,3);                          % random start without overlaps
while size(x,1) < N
    p = 8*(2*rand(1,3) - 1);
    if isempty(x) || min(sqrt(sum((x - p).^2, 2))) > 2.1, x(end+1,:) = p; end
end
v = zeros(N,3);
nsteps = round(T/dt);
for s = 1:nsteps
    % drag f = -M^{-1} v, held over the step (first order in dt)
    f = -reshape(mobility_matrix(x) \ reshape(v', [], 1), 3, N)';
    Frep = zeros(N,3);
    for i = 1:N
        d = x(i,:) - x;  r = sqrt(sum(d.^2, 2));  r(i) = Inf;
        h = max(r - 2, 0.01);
        Frep(i,:) = sum(d./r .* (F0rep*alpha./expm1(alpha*h)), 1);
    end
    x = x + dt*v;
    v = v + dt/St*([0 0 -1] + f + Frep);
end
fprintf('mean settling velocity (single particle = -1): %.3f\n', mean(v(:,3)));
plot3(x(:,1), x(:,2), x(:,3), 'o'); axis equal
