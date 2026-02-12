function [I,Ideriv] = computeExteriorIntegral(lambda, n, a, b, c)

h = sqrt(a^2-b^2);
k = sqrt(a^2-c^2);

index = 1;
for i=0:n
  for j=0:2*i
    if  lambda > 0 

	 I(index) = quad(@(t)integrandForExterior(t,i,j,a,b,c),0, ...
			 1./lambda);
	 t = 1./lambda;
	 Enp = calcLame(1./t, i, j, a, b, c);
	 Ideriv(index) = (-1/lambda^2)*(1.0/(Enp.^2*sqrt(1-k^2*t^2)*sqrt(1-h^2*t^2)));
    else 
	 I(index) = quad(@(t)integrandForExterior(t,i,j,a,b,c),1./lambda, ...
			 0);
	 Ideriv(index) = 0; % right now, never need Ideriv for
                            % lambda < 0... it may be different
                            % from the above expression.
%	 fprintf('called negative lambda function!\n');
    end      
	 index = index+1;
  end
end
