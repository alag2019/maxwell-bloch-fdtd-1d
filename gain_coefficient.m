function g = gain_coefficient(N,d,T2,lam0,n)
%GAIN_COEFFICIENT  Line-centre intensity gain (1/m) of a two-level medium.
c = 299792458; e0 = 8.8541878128e-12; hb = 1.054571817e-34;
g = N*d^2*T2*2*pi*c/lam0/(hb*e0*n*c);
end
