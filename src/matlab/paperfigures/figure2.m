addpath('../common','../meshing','../ellharm');
deltaSphere = [2e-1 1e-1 5e-2 1e-2 5e-3 1e-3 5e-4 2e-4];

pnt = [0 0 0];
q   = 1;
epsIn = 4;
epsOut = 80;
convFactor = 332.112; % to get energies in kcal/mol

for i=1:length(deltaSphere)
  a = 1+deltaSphere(i); 
  b = 1+0.5*deltaSphere(i);
  c = 1+0.1*deltaSphere(i);
  
  phiAnalytical(i) = 0.5 * convFactor * analyticalEllipsoid(a,b,c,pnt,q,10,epsIn,epsOut);
end

exactSphere = 0.5 * convFactor  *(1/epsOut - 1/epsIn);

figure;
loglog(deltaSphere, abs(phiAnalytical-exactSphere),'-s','linewidth',2);
set(gca,'fontsize',16);
xlabel('Axis Perturbation \Delta (Angstrom)');
ylabel('Deviation from sphere result (kcal/mol)');
