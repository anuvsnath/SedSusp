% Falling cloud with and without particle inertia.
addpath(fileparts(fileparts(mfilename('fullpath'))));
rand('seed', 1);                         % use rng(1) in MATLAB if preferred
N = 300;
x0 = zeros(0,3);
while size(x0,1) < N
    p = 2*rand(1,3) - 1;
    if norm(p) <= 1, x0(end+1,:) = p; end
end
for St = [0 1]
    out = simulate_cloud(x0, struct('St',St, 'dt',0.1, 'tmax',10, 'save_every',50));
    X = out.x(:,:,end);
    figure; plot3(X(:,1), X(:,2), X(:,3), '.'); axis equal
    title(sprintf('N = %d, St = %g, t = %g', N, St, out.t(end)))
end
