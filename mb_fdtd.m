function o = mb_fdtd(p)
%MB_FDTD  1D FDTD of Maxwell's equations coupled to a two-level medium.
%   Medium (between x1 and x2), carrier-resolved, no rotating-wave approximation:
%     P'' + (2/T2) P' + w0^2 P = -(2 w0 d^2/hbar) N E ,  N = N_upper - N_lower
%     N'  = -(N - N0)/T1 + 2/(hbar w0) E P'
%   p.dx grid step (m), p.nx cells, p.i1 p.i2 first/last cell of the medium,
%   p.nbg index outside, p.nslab host index of the medium, p.lam0 (m), p.d dipole
%   (C m), p.T1, p.T2 (s), p.N0 pumped inversion density (1/m^3, > 0 is gain),
%   p.t total time (s), p.isrc, p.idet source and detector cells, p.E0 pulse
%   amplitude (V/m), p.tw pulse width (s).
%   o: t, Edet field at detector, N inversion profile at the end, Nmid(t) at the centre, Nav(t) mean, x
c = 299792458; e0 = 8.8541878128e-12; mu0 = 1/(e0*c^2); hb = 1.054571817e-34;
n = p.nbg*ones(p.nx,1); k = (p.i1:p.i2)'; n(k) = p.nslab; eps = n.^2*e0;
dt = 0.95*p.dx/(c*min(n)); nt = ceil(p.t/dt); w0 = 2*pi*c/p.lam0; K = 2*w0*p.d^2/hb; g = 2/p.T2;
E = zeros(p.nx,1); H = zeros(p.nx-1,1); P = zeros(numel(k),1); Pm = P; N = p.N0*ones(numel(k),1);
cE = dt./(eps(2:end-1)*p.dx); cH = dt/(mu0*p.dx); m = (c*dt/p.nbg-p.dx)/(c*dt/p.nbg+p.dx);
o.t = (1:nt)'*dt; o.Edet = zeros(nt,1); o.Nmid = zeros(nt,1); o.Nav = o.Nmid; im = ceil(numel(k)/2);
D = 1+g*dt/2; d1 = (2-w0^2*dt^2)/D; d2 = (1-g*dt/2)/D; d3 = dt^2*K/D; r1 = dt/p.T1; r2 = 2/(hb*w0);
tc = 4*p.tw; s = p.E0*exp(-((o.t-tc)/p.tw).^2).*sin(w0*(o.t-tc))*(2*c*dt/(p.nbg*p.dx));
for it = 1:nt
    H = H+cH*(E(2:end)-E(1:end-1));
    a = E(2); b = E(end-1); Ek = E(k);
    Pn = d1*P-d2*Pm-d3*N.*Ek; dP = Pn-P; Pm = P; P = Pn;
    E(2:end-1) = E(2:end-1)+cE.*(H(2:end)-H(1:end-1)); E(k) = E(k)-dP./eps(k);
    E(p.isrc) = E(p.isrc)+s(it)/2;
    E(1) = a+m*(E(2)-E(1)); E(end) = b+m*(E(end-1)-E(end));
    N = N-r1*(N-p.N0)+r2*(0.5*(E(k)+Ek)).*dP;
    o.Edet(it) = E(p.idet); o.Nmid(it) = N(im); o.Nav(it) = mean(N);
end
o.N = N; o.x = (0:p.nx-1)'*p.dx; o.k = k;
end
