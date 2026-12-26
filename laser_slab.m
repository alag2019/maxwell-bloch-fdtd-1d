function p = laser_slab()
%LASER_SLAB  Example parameters: slab resonator of order 9 at 1.5 um.
p.lam0 = 1.5e-6; p.nslab = 3.5; p.nbg = 1; L = 9*p.lam0/(2*p.nslab); nc = 135; p.dx = L/nc;
p.nx = 260; p.i1 = 60; p.i2 = p.i1+nc-1; p.isrc = 20; p.idet = 240;
p.d = 1e-29; p.T1 = 1e-12; p.T2 = 50e-15; p.E0 = 1e3; p.tw = 10e-15; p.N0 = 0; p.t = 1e-12;
end
