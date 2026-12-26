% Fabry-Perot laser: a pumped slab (n = 3.5, 1.93 um) started by a weak pulse.
clear; close all; p = laser_slab(); g1 = gain_coefficient(1,p.d,p.T2,p.lam0,p.nslab);
L = (p.i2-p.i1+1)*p.dx; Rf = ((p.nslab-1)/(p.nslab+1))^2; Nth = log(1/Rf)/L/g1;
fprintf('threshold inversion %.3g per cm^3\n',Nth*1e-6);
p.t = 3.5e-12; p.N0 = 2*Nth; o = mb_fdtd(p);
figure('Color','w','Position',[100 100 950 330]);
subplot(1,3,1); plot(o.t*1e12,o.Edet/1e6); xlabel('t (ps)'); ylabel('E at detector (MV/m)'); grid on;
subplot(1,3,2); plot(o.t*1e12,o.Nav/Nth); xlabel('t (ps)'); ylabel('mean N / N_{th}'); grid on;
subplot(1,3,3); plot(o.x(o.k)*1e6,o.N/Nth); xlabel('x (\mum)'); ylabel('N(x) / N_{th}'); title('spatial hole burning'); grid on;
saveas(gcf,'example.png'); a = o.Edet(o.t > 3e-12);
fprintf('steady output amplitude %.3g V/m, mean inversion %.3f N_th\n',sqrt(2*mean(a.^2)),mean(o.N)/Nth);
