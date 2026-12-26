c = 299792458; hb = 1.054571817e-34; e0 = 8.8541878128e-12;
% 1) weak pulse through an absorbing / amplifying slab: analytic Lorentz medium
p = struct('lam0',1.5e-6,'nslab',1,'nbg',1,'dx',25e-9,'nx',320,'i1',60,'i2',259,'isrc',20,'idet',300, ...
    'd',1e-29,'T1',1e-12,'T2',50e-15,'E0',1,'tw',15e-15,'N0',0,'t',0.7e-12);
r = mb_fdtd(p); L = 200*p.dx; w0 = 2*pi*c/p.lam0; w = w0*linspace(0.97,1.03,25); F = exp(1i*r.t*w);
for N0 = [-1e25 1e25]
    p.N0 = N0; o = mb_fdtd(p); tn = (o.Edet.'*F)./(r.Edet.'*F);
    n = sqrt(1-2*w0*p.d^2/(hb*e0)*N0./(w0^2-w.^2-2i*w/p.T2)); q = (n-1)./(n+1);
    ta = (1-q.^2).*exp(1i*(n-1).*w*L/c)./(1-q.^2.*exp(2i*n.*w*L/c));
    assert(max(abs(tn./ta-1)) < 0.03,'transmission error %g',max(abs(tn./ta-1)));
end
g = gain_coefficient(1e25,p.d,p.T2,p.lam0,1); assert(abs(log(abs(ta(13))^2)/(g*L)-1) < 0.01,'gain coefficient');
% 2) laser threshold of a Fabry-Perot slab: N_th = ln(1/R)/(g1 L)
p = laser_slab(); L = 9*p.lam0/(2*3.5); Nth = log(1/(2.5/4.5)^2)/L/gain_coefficient(1,p.d,p.T2,p.lam0,3.5);
f = [0.9 1.1];
for j = 1:2
    p.N0 = f(j)*Nth; p.t = 0.9e-12; o = mb_fdtd(p); E = @(a,b) rms(o.Edet(o.t > a & o.t < b)); G(j) = E(0.7e-12,0.8e-12)/E(0.4e-12,0.5e-12); %#ok<SAGROW>
end
assert(G(1) < 1 && G(2) > 1,'threshold: growth factors %g %g',G);
disp('PASS maxwell-bloch-fdtd-1d');
