addpath('../common','../meshing');

have_elliptic_package = 0;

if have_elliptic_package
  addpath('../elliptic_package');  % you will need to install this
else
  fprintf(['No elliptic_package has been specified. Will skip some' ...
	   ' of the checks\n']);
end
  
% set of ellipsoid mesh resolutions
Ntest = [3 5 8 10 12 15];

% which tests to run
test1 = 1; % sphere surf. area using mesh from ellipsoid()
test2 = 1; % actual ellipsoid surf. area: needs elliptic_package

if test1
% test 1: sphere area
for i=1:length(Ntest)
  r=1;
  [tri,x,y,z,a,c,n]=makeEllipsoidMesh(0,0,0,r,r,r,Ntest(i));
  areas(i) = sum(a);
  Npanels(i) = length(a);
end
analyticalSph = 4*pi*r^2;
figure;
a=loglog(Npanels,abs(analyticalSph-areas),'-o','linewidth',2);
set(gca,'fontsize',16);
xlabel('Number of triangles');
ylabel('Deviation from analytical');
title('Test 1: Convergence of sphere surface area');
end

if test2
  if ~have_elliptic_package 
    fprintf('Cannot run the ellipsoid area check without elliptic_package!\n');
    return
  end
  
% test 2: ellipsoid areas
alpha = (rand(1,3)*8)+1;
for i=1:length(Ntest)
  [tri,x,y,z,a,c,n]=makeEllipsoidMesh(0,0,0,alpha(1),alpha(2), ...
												  alpha(3),Ntest(i));
  areas(i) = sum(a);
  Npanels(i) = length(a);
end
alphasort=sort(alpha,'descend');
aa=alphasort(1); bb=alphasort(2); cc=alphasort(3);
alphaArea = acos(cc/aa);
m = (bb^2-cc^2)/bb^2/sin(alphaArea)/sin(alphaArea);
[F,E]= elliptic12(alphaArea,m,1e-6);
analytical=2*pi*(cc^2+bb*sqrt(aa^2-cc^2)*E + (bb*cc^2/sqrt(aa^2- ...
																  cc^2))*F);
figure;
a=loglog(Npanels,abs(analytical-areas),'-o','linewidth',2);
set(gca,'fontsize',16);
xlabel('Number of triangles');
ylabel('Deviation from analytical');
title('Test 2: Convergence of ellipsoid surface area');
end
