function [phiReact,Enp,Bnp,lameProductsForSourcePoint] = ...
    analyticalEllipsoid(a,b,c,pnts,q,Nmax, epsIn,epsOut)

numcharges = size(pnts,1);
Enp = zeros((Nmax+1)^2,numcharges);

gamma = transpose(computeRomainNormalizationConstants(Nmax,a,b,c));

scaleNvector = [];
for n=0:Nmax
  scaleNvector = [scaleNvector; 4*pi*ones(2*n+1,1)/(2*n+1)];
end

index = 1;
[Inp_at_b, Inpderiv_at_b] = computeExteriorIntegral(a, ...
						  n, a, b, c);
for n=0:Nmax
  for p=0:2*n
    [Enp_at_b(index),Ederiv_at_b(index)] = calcLame(a, n, p, a, b, c);
    
    Fnp_at_b(index) = (2*n+1)*Enp_at_b(index)*Inp_at_b(index);
    Fderiv_at_b(index) = (2*n+1)*(Enp_at_b(index)*Inpderiv_at_b(index) + Ederiv_at_b(index)*Inp_at_b(index));
    
    Etilde_at_b(index) = Ederiv_at_b(index)/Enp_at_b(index);
    Ftilde_at_b(index) = Fderiv_at_b(index)/Fnp_at_b(index);
    
    index = index + 1;
  end
end

Enp = 0*scaleNvector;


for qIndex = 1:numcharges
  srcEll = approxCartToEll(a,b,c,pnts(qIndex,:));
  lameProductsForSourcePoint(:,qIndex) = calcLameProduct(a,b,c,srcEll,Nmax);
  EperQ(:,qIndex) = scaleNvector .* (1./gamma) .* ...
      lameProductsForSourcePoint(:,qIndex);
  Enp = Enp+EperQ(:,qIndex)*q(qIndex);
end

Bnp = ((epsIn-epsOut)/epsIn/epsOut) * ...
      (Fnp_at_b./Enp_at_b) .* ...
      (1.0./(1-(epsIn/epsOut)*Etilde_at_b./Ftilde_at_b)) .* ...
       transpose(Enp);
Bnp2 = (1/epsIn -1/epsOut) * ...
       1./((epsIn/epsOut)*(Ederiv_at_b./Fderiv_at_b)-(Enp_at_b./Fnp_at_b)) .* ...
       transpose(Enp);  % two different ways of writing things
                        % down, you can check Bnp=Bnp2
phiReact = Bnp*lameProductsForSourcePoint;
