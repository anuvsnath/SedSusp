function out = simulate_cloud(x0, opt)
% Settling cloud of N identical point particles (RK4, all particles together).
% Units: length = cloud radius, velocity = initial cloud settling speed.
% Positions are in the frame of an isolated settling particle.
%
%   opt.St       Stokes number (default 0)
%   opt.small_st true: first-order-in-St velocity, v = u - St (u.grad)u
%   opt.l        Oseen inertial length (default Inf = Stokeslet)
%   opt.dt, opt.tmax, opt.save_every
%   out.t (1-by-K), out.x, out.v (N-by-3-by-K)
def = struct('St',0, 'small_st',false, 'l',Inf, 'dt',0.1, 'tmax',10, 'save_every',10);
if nargin < 2, opt = struct(); end
for f = fieldnames(def)'
    if ~isfield(opt, f{1}), opt.(f{1}) = def.(f{1}); end
end
if opt.small_st && ~isinf(opt.l)
    error('small_st is only implemented for the Stokeslet (l = Inf)');
end
N = size(x0,1);
F = [0 0 -5/(8*N)];
inertial = opt.St > 0 && ~opt.small_st;
y = [x0, zeros(N,3)];                    % columns: x, v
nsteps = round(opt.tmax/opt.dt);
K = floor(nsteps/opt.save_every) + 1;
out.t = zeros(1,K);  out.x = zeros(N,3,K);  out.v = zeros(N,3,K);
m = 0;
for s = 0:nsteps
    k1 = rhs(y, F, opt, inertial);
    if mod(s, opt.save_every) == 0
        m = m + 1;
        out.t(m) = s*opt.dt;
        out.x(:,:,m) = y(:,1:3);
        if inertial, out.v(:,:,m) = y(:,4:6); else, out.v(:,:,m) = k1(:,1:3); end
    end
    if s == nsteps, break; end
    k2 = rhs(y + opt.dt/2*k1, F, opt, inertial);
    k3 = rhs(y + opt.dt/2*k2, F, opt, inertial);
    k4 = rhs(y + opt.dt*k3,   F, opt, inertial);
    y = y + opt.dt/6*(k1 + 2*k2 + 2*k3 + k4);
end
end

function dy = rhs(y, F, opt, inertial)
x = y(:,1:3);
u = induced_velocity(x, F, opt.l);
if inertial
    v = y(:,4:6);
    dy = [v, (u - v)/opt.St];
else
    if opt.small_st, u = u - opt.St*advective_correction(x, F, u); end
    dy = [u, zeros(size(u))];
end
end
