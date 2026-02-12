addpath('../common','../meshing','../ellharm');
loadconstants;

a = 15; b = 12; c = 10;
pnt = [3 4 5];

qVec = 1;
pqr = struct('xyz',pnt,'q',qVec,'rads',0*qVec);
epsIn = 4;
epsOut = 80;
convFactor = 332.112;

E_analytical = 0.5 *convFactor*analyticalEllipsoid(a,b,c,pnt,qVec,10, ...
						  epsIn,epsOut)

Ntest = [3 5 10 15];
for i=1:length(Ntest)
  [tri,x,y,z,areas,centroids,normals]=makeEllipsoidMesh(0,0,0, ...
						  a,b,c,Ntest(i));
  meshX = x(tri)'; meshY = y(tri)'; meshZ = z(tri)';
  meshData = struct('face',tri,'X',meshX,'Y',meshY,'Z',meshZ);
  Npanels(i) = length(areas);
  
  [A] = collocation_mesh(meshData,centroids,normals,areas);
  [B,C] = chargeCollocation_mesh(meshData,centroids,normals,areas, ...
				 pqr);
  [Aqual,Bqual,Cqual]=generate_ecfqual_matrices(A,B,C,areas,E_0, ...
						E_inf,epsIn,epsOut);
  
  E_bem(i) = 0.5 * convFactor * 4 * pi * (qVec' * Cqual * (Aqual \ (Bqual* ...
						  qVec)))
end

loglog(Npanels,abs(E_analytical-E_bem),'-x','linewidth',2);
set(gca,'fontsize',16);
xlabel('Number of boundary elements');
ylabel('Deviation between BEM and analytical results (kcal/mol)');
