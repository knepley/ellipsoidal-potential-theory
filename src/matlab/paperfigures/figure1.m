addpath('../common','../meshing','../ellharm');

testOption = 1;  % choose 1, 2, 3, or make up your own! =)

switch testOption
 case 1
  % expected convergence
  a = 2; b = 1.5; c = 1;
  sourcepoint = [0 0 0.5];
  destpoint = [0 0 2];
 case 2
  % messy convergence but clear
  a = 15; b = 12; c = 10;
  sourcepoint = [12 1 1];
  destpoint   = [0 14 3];
 case 3
  % gets better accuracy than case 1 but stagnates at n = 8-10
  a = 15; b = 12; c = 10;
  sourcepoint = [1 1 1];
  destpoint = [2 1 12];
end

phiExact = 1./norm(sourcepoint-destpoint);

maxOrder = 10;
for k=1:maxOrder
  ordervector(k) = k+1;
  [E,gamma] = computeSourceExpansionMatrix(a,b,c,sourcepoint,ordervector(k));
  F = computeDestExpansionMatrix(a,b,c,destpoint,ordervector(k));
  foo(k) = F*E;
end

figure;
subplot(2,2,1);
semilogy(abs(E),'linewidth',1.8)
axis([0 length(E) 0 max(abs(E))])
set(gca,'fontsize',14)
title('|| E_n^p ||')

subplot(2,2,2);
set(gca,'fontsize',14)
semilogy(abs(F),'linewidth',1.8)
axis([0 length(E) min(abs(F)) max(abs(F))])
title('|| F_n^p ||')

subplot(2,2,3);
set(gca,'fontsize',14)
semilogy(gamma,'linewidth',1.8);
axis([0 length(E) min(gamma) max(gamma)])
title('\gamma_n^p')

subplot(2,2,4);
set(gca,'fontsize',14)
semilogy(ordervector,abs(phiExact-foo)/norm(phiExact),'linewidth',1.8)
title('Relative error in potential')

