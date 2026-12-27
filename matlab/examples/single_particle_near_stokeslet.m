% A particle settling past a fixed Stokeslet: St = 0, full inertia, small-St.
function single_particle_near_stokeslet()
St = 0.001;
sep = 10^-1.5 * sqrt(St);
tspan = [1e-7 1e-2];
y0 = [sep; 0; sep];
opts = odeset('RelTol',1e-8, 'AbsTol',1e-12);
[T0,Y0] = ode45(@(t,y) flow(y), tspan, y0, opts);
[T1,Y1] = ode45(@(t,y) [y(4:6); (flow(y(1:3)) - y(4:6))/St], tspan, [y0; flow(y0)], opts);
[T2,Y2] = ode45(@(t,y) flow(y) - St*advect(y, flow(y)), tspan, y0, opts);
d = @(Y) sqrt(sum(Y(:,1:3).^2, 2))/sqrt(St);
loglog(T0, d(Y0), T1, d(Y1), '--', T2, d(Y2), '-.');
legend('St = 0', 'full inertia', 'small-St expansion');
xlabel('t'); ylabel('r / St^{1/2}');
end

function u = flow(y)          % settling velocity plus Stokeslet background
r = norm(y(1:3));
u = [-0.75*y(1)*y(3)/r^3;
     -0.75*y(2)*y(3)/r^3;
     -(1 + 0.75*(1/r + y(3)^2/r^3))];
end

function a = advect(y, w)     % (w . grad) u, by central differences
h = 1e-6*norm(y);
a = (flow(y + h*w/norm(w)) - flow(y - h*w/norm(w))) * norm(w)/(2*h);
end
