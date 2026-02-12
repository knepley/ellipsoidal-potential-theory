#!/usr/bin/env python
from math import sqrt, copysign, pi
import sys, unittest
import numpy as np

# Simple numerical integration routines
#   These should be improved by translating quadgk() from Matlab

def integrateTrapezoid(f, a, b, steps):
  '''Trapezoid Rule'''
  h = (b-a)/steps
  s = sum(f(a+i*h) for i in range(1, steps))
  return (h/2.0)*(f(a)+f(b)+2.0*s2)

def integrateMidpoint(f, a, b, steps):
  '''Midpoint Rule'''
  h  = (b-a)/steps
  a1 = a+h/2
  s  = sum(f(a1+i*h) for i in range(0, steps))
  return h*s

def integrate(f, a, b, steps):
  '''Simpson's Rule'''
  h  = (b-a)/steps
  a1 = a+h/2
  s1 = sum(f(a1+i*h) for i in range(0, steps))
  s2 = sum(f(a +i*h) for i in range(1, steps))
  return (h/6.0)*(f(a)+f(b)+4.0*s1+2.0*s2)

class EllipsoidalSystem(object):
  def __init__(self, a, b, c = None):
    '''The ellipsoidal coordinate system is defined by three axes a >= b >= c
    - a,b,c can be the semiaxes of the reference ellipsoid
    - a,b can be a list of points and radii so that an ellipse can be estimated (c omitted)'''
    if not isinstance(a, int) and not isinstance(a, float):
      a, b, c = self.estimateShape(a, b)
    assert(a >= b)
    assert(b >= c)
    self.a = a
    self.b = b
    self.c = c
    # The h and k lengths, 0 < h < k, are defined by Romain (4) or Hobson (???)
    self.h2 = a*a - b*b
    self.h = sqrt(self.h2)
    self.k2 = a*a - c*c
    self.k = sqrt(self.k2)
    return

  def estimateShape(self, points, radii):
    '''Calculate an approximate ellipse for the sphere set'''
    N, dim = points.shape
    masses = radii**3
    M      = sum(masses)
    r0     = np.dot(masses, points) / M
    r      = np.array(points)
    for i in range(len(r)):
      r[i] = points[i] - r0

    I = np.zeros((dim, dim))
    I[0,0] = sum(masses * (r[:,1]**2 + r[:,2]**2 + (2.0/5.0) * radii**2))
    I[1,1] = sum(masses * (r[:,0]**2 + r[:,2]**2 + (2.0/5.0) * radii**2))
    I[2,2] = sum(masses * (r[:,0]**2 + r[:,1]**2 + (2.0/5.0) * radii**2))
    I[0,1] = -sum(masses * r[:,0] * r[:,1])
    I[1,0] = I[0,1]
    I[0,2] = -sum(masses * r[:,0] * r[:,2])
    I[2,0] = I[0,2]
    I[1,2] = -sum(masses * r[:,1] * r[:,2])
    I[2,1] = I[1,2]

    ev, V = np.linalg.eig(I)
    ev.sort()
    Ixx = ev[0]
    Iyy = ev[1]
    Izz = ev[2]

    g = 5.0/(2.0*M)
    a = sqrt(g * (-Ixx + Iyy + Izz))
    b = sqrt(g * ( Ixx - Iyy + Izz))
    c = sqrt(g * ( Ixx + Iyy - Izz))
    return a, b, c

  def cartesianCoords(self, l, m, n):
    '''Takes in a triplet of ellipsoidal coordinates (l, m, n), and returns a triplet of Cartesian coordinates (x, y, z)
    - The coordinates satisfy k^2 \le l^2 < \infty, h^2 \le m^2 \le k^2, 0 \le n^2 \le h^2'''
    h2 = self.h2
    k2 = self.k2
    # Romain (7)
    x = sqrt((l*l*m*m*n*n)/(h2*k2))
    y = sqrt(((l*l - h2)*(m*m - h2)*(h2 - n*n))/(h2*(k2 - h2)))
    z = sqrt(((l*l - k2)*(k2 - m*m)*(k2 - n*n))/(k2*(k2 - h2)))
    # These determine what quadrant we are in
    #   This is based on the Cartesian representation given in Romain Table III
    if l*m*n < 0:
      x = -x
    if l*n   < 0:
      y = -y
    if l*m   < 0:
      z = -z
    return x, y, z

  def ellipsoidalCoords(self, x, y, z):
    '''Takes in a triplet of Cartesian coordinates (x, y, z) and returns a triplet of ellipsoidal coordinates (l, m, n)'''
    from math import pi, cos, acos
    h2 = self.h2
    k2 = self.k2
    # Use Romain (6) for approximate values
    a1  = -(x*x + y*y + z*z + h2 + k2)
    a2  = x*x*(h2 + k2) + y*y*k2 + z*z*h2 + h2*k2
    a3  = -x*x*h2*k2
    Q   = (a1*a1 - 3.*a2)/9.
    R   = (9.*a1*a2 - 27.*a3 - 2.*a1*a1*a1)/54.
    cth = R/(sqrt(Q*Q*Q))
    th  = acos(cth)
    #   Wikipedia http://en.wikipedia.org/wiki/List_of_trigonometric_identities
    #     cos x = 4 cos^3 x/3 - 3 cos x/3
    #     4 x^3 - 3x - v = 0  ==> {a = 4, b = 0, c = -3, d = -v}
    #     Discriminant = 18abcd - 4b^3d + b^2c^2 - 4ac^3 - 27a^2d^2
    #                  = 0 - 0 + 0 + 432 - 432*v^2 = 432*(1 - v^2) > 0 so 3 real roots
    #     r1 = -1/3a (cbrt((27a^2d + sqrt(729a^4d^2 + 108a^3c^3))/2) + cbrt((27a^2d - sqrt(729a^4d^2 + 108a^3c^3))/2))
    #        = -1/12 (cbrt((432d + 432 sqrt(d^2 - 1))/2) + cbrt((432d - 432 sqrt(d^2 - 1))/2))
    #        = -cbrt(216)/12 (cbrt((d + sqrt(v^2 - 1))) + cbrt((d - sqrt(v^2 - 1))))
    #        = cbrt(216)/(12) (cbrt(cth - i sth) + cbrt(cth + i sth))
    lambda2 = [cos(th/3), cos((th + 4*pi)/3), cos((th + 2*pi)/3)]
    print map(lambda x: 2*sqrt(Q)*x - a1/3, lambda2)
    l, m, n = map(sqrt, map(lambda x: 2*sqrt(Q)*x - a1/3, lambda2))
    # Improve the estimate
    #   Get $\min(\lambda^2_i, |\lambda^2 - h^2|, |\lambda^2_i - k^2|)$
    #   Rewrite ellipsoid cubic so that smallest value is root
    #   Solve the equation using Newton
    #   Transform back
    if x*y*z < 0:
      l = -l
    if x*y < 0:
      m = -m
    if x*z < 0:
      n = -n
    return l, m, n

  def getLameType(self, n, p):
    '''Given (n,p) return (t,tp), where t is the type of Lame function and tp is the p for that type
    - See Romain Table I'''
    r = n/2
    if p < r+1:
      return 'K', p
    elif p < (n-r) + (r+1):
      return 'L', p - (r+1)
    elif p < (n-r) + (n-r) + (r+1):
      return 'M', p - (n-r) - (r+1)
    elif p < 2*n+1:
      return 'N', p - (n-r) - (n-r) - (r+1)
    raise RuntimeError('Invalid entry n,p: %d,%d' % (n, p))

  def getLameSize(self, n, t):
    '''Return the number of functions of a given Lame type for order n (the range of tp)
    - See Romain Table I'''
    if   t == 'K': return r+1
    elif t == 'L': return n-r
    elif t == 'M': return n-r
    elif t == 'N': return r
    raise RuntimeError('Invalid Lame type '+str(t))

  def getLameCoefficientMatrix(self, t, n):
    '''For a given Lame type and order n, return the tridiagonal matrix
    - The eigenvectors of this matrix give the coefficients for the polynomial P in the Lame function definition
    - The expressions come from Romain Annex 3'''
    # OPT: We could memoize this
    alpha = self.h2
    beta  = self.k2 - self.h2
    gamma = alpha - beta
    r     = n/2
    if t == 'K':
      i = np.array(range(0, r+1))
      g = (-(2*i + 2)*(2*i + 1)*beta)[:-1]
      if n%2: # n is odd
        d = ((2*r + 1)*(2*r + 2) - 4*i*i)*alpha + (2*i + 1)*(2*i + 1)*beta
        f = (-alpha*(2*(r - i) + 2)*(2*(r + i) + 1))[1:]
      else: # n is even
        d = 2*r*(2*r + 1)*alpha - 4*i*i*gamma
        f = (-alpha*(2*(r - i) + 2)*(2*(r + i) - 1))[1:]
    elif t == 'L':
      i = np.array(range(0, n-r))
      g = (-(2*i + 2)*(2*i + 3)*beta)[:-1]
      if n%2: # n is odd
        d = (2*r + 1)*(2*r + 2)*alpha - (2*i + 1)*(2*i + 1)*gamma
        f = (-alpha*(2*r - 2*i + 2)*(2*r + 2*i + 1))[1:]
      else: # n is even
        d = (2*r*(2*r + 1) - (2*i + 1)*(2*i + 1))*alpha + (2*i + 2)*(2*i + 2)*beta
        f = (-alpha*(2*r - 2*i)*(2*r + 2*i + 1))[1:]
    elif t == 'M':
      i = np.array(range(0, n-r))
      g = (-(2*i + 2)*(2*i + 1)*beta)[:-1]
      if n%2: # n is odd
        d = ((2*r + 1)*(2*r + 2) - (2*i + 1)*(2*i + 1))*alpha + 4*i*i*beta
        f = (-alpha*(2*r - 2*i + 2)*(2*r + 2*i + 1))[1:]
      else: # n is even
        d = 2*r*(2*r + 1)*alpha - (2*i + 1)*(2*i + 1)*gamma
        f = (-alpha*(2*r - 2*i)*(2*r + 2*i + 1))[1:]
    elif t == 'N':
      i = np.array(range(0, r))
      g = (-(2*i + 2)*(2*i + 3)*beta)[:-1]
      if n%2: # n is odd
        d = (2*r + 1)*(2*r + 2)*alpha - (2*i + 2)*(2*i + 2)*gamma
        f = (-alpha*(2*r - 2*i)*(2*r + 2*i + 3))[1:]
      else: # n is even
        d = 2*r*(2*r + 1)*alpha - (2*i + 2)*(2*i + 2)*alpha + (2*i + 1)*(2*i + 1)*beta
        f = (-alpha*(2*r - 2*i)*(2*r + 2*i + 1))[1:]
    M = np.diag(g, 1) + np.diag(d) + np.diag(f, -1)
    p, V = np.linalg.eig(M)
    return np.transpose(V)

  def computeLameCoefficients(self, n, p):
    '''Return the coefficients for the polynomial P'''
    t, tp = self.getLameType(n, p)
    B     = self.getLameCoefficientMatrix(t, n)
    return B[tp]

  def calcLame(self, n, p, l, signm = 1, signn = 1):
    '''Evaluate E^p_n(l)
    - The signs of \mu and \nu are necessary in order to determine the sign of \psi'''
    signh = copysign(1, signm*l)
    signk = copysign(1, signn*l)
    t, tp = self.getLameType(n, p)
    B     = self.getLameCoefficientMatrix(t, n)
    r     = n/2
    l2    = float(l*l)
    # This comes from Romain Table II
    if   t == 'K':
      m   = r
      psi = pow(l, n-2*r)
    elif t == 'L':
      m   = n-r-1
      psi = pow(l, 1-n+2*r)*signh*sqrt(abs(l2 - self.h2))
    elif t == 'M':
      m   = n-r-1
      psi = pow(l, 1-n+2*r)*signk*sqrt(abs(l2 - self.k2))
    elif t == 'N':
      m   = r-1
      psi = pow(l, n-2*r)*signh*signk*sqrt(abs((l2 - self.k2)*(l2 - self.h2)))
    else: raise RuntimeError('Invalid Lame type '+str(t))
    # Romain (30) \sum^m_{j=0} b_j (1 - \frac{\lambda^2}{h^2}) = \sum^m_{j=0} b_j \Lambda^j
    Lambda_Romain = (1.0 - (l2/self.h2)) # Romain bottom of p.252
    b = B[tp]
    # Normalize b so that the highest power of lambda has coefficient unity
    # Romain p242 and Dassios (D9,D10 and their gamma in B16-B20)
    b = b/(b[-1]/pow(-self.h2,len(b)-1))
    P = b[m]
    for j in range(m-1, -1, -1):
      P = P*Lambda_Romain + b[j]
    return psi*P

  def calcLameDerivative(self, n, p, l, signm = 1, signn = 1):
    '''Evaluate \frac{dE^p_n(l)}{dl}
    - The signs of \mu and \nu are necessary in order to determine the sign of \psi'''
    signh = copysign(1, signm*l)
    signk = copysign(1, signn*l)
    t, tp = self.getLameType(n, p)
    B     = self.getLameCoefficientMatrix(t, n)
    r     = n/2
    l2    = float(l*l)
    # This comes from Romain Table II
    if   t == 'K':
      m      = r
      psi    = pow(l, n-2*r)
      psider = (n-2*r)*pow(l, n-2*r-1)
    elif t == 'L':
      m      = n-r-1
      psi    = pow(l, 1-n+2*r)*signh*sqrt(abs(l2 - self.h2))
      psider = (1-n+2*r)*pow(l, -n+2*r)*signh*sqrt(abs(l2 - self.h2)) + pow(l, 2-n+2*r)*signh/sqrt(abs(l2 - self.h2))
    elif t == 'M':
      m      = n-r-1
      psi    = pow(l, 1-n+2*r)*signk*sqrt(abs(l2 - self.k2))
      psider = (1-n+2*r)*pow(l, -n+2*r)*signk*sqrt(abs(l2 - self.k2)) + pow(l, 2-n+2*r)*signk/sqrt(abs(l2 - self.k2))
    elif t == 'N':
      m      = r-1
      psi    = pow(l, n-2*r)*signh*signk*sqrt(abs((l2 - self.k2)*(l2 - self.h2)))
      psider = ((n-2*r)*pow(l, n-2*r-1)*signh*signk*sqrt(abs((l2 - self.k2)*(l2 - self.h2))) +
                pow(l, n-2*r+1)*signh*signk*sqrt(abs((l2 - self.k2)/(l2 - self.h2))) +
                pow(l, n-2*r+1)*signh*signk*sqrt(abs((l2 - self.h2)/(l2 - self.k2))))
    else: raise RuntimeError('Invalid Lame type '+str(t))
    # Romain (30) \sum^m_{j=0} b_j (1 - \frac{\lambda^2}{h^2}) = \sum^m_{j=0} b_j \Lambda^j
    Lambda_Romain = (1.0 - (l2/self.h2)) # Romain bottom of p.252
    b    = B[tp]
    # Normalize b so that the highest power of lambda has coefficient unity
    # Romain p242 and Dassios (D9,D10 and their gamma in B16-B20)
    b    = b/(b[-1]/pow(-self.h2,len(b)-1))
    P    = b[m]
    for j in range(m-1, -1, -1):
      P    = P*Lambda_Romain + b[j]
    # P' = \sum^{m-1}_{k=0} c_k \Lambda^k where c_k = b_{k+1} (-2 (k+1) \frac{\lambda}{h^2})
    Pder = b[m]*(-2*m*float(l)/self.h2)
    for k in range(m-2, -1, -1):
      Pder = Pder*Lambda_Romain + b[k+1]*(-2*(k+1)*l/self.h2)
    return psider*P + psi*Pder

  def calcI(self, n, p, l, signm = 1, signn = 1):
    '''Evaluate I^p_n(l) = \int^{1/l}_0 \frac{t^{2n} dt}{(E^p_n(1/t))^2 \sqrt{1 - k^2 t^2}\sqrt{1 - h^2 t^2}}'''
    l  = float(l)
    k2 = self.k2
    h2 = self.h2
    N  = 10000
    def integrand(t):
      t2 = t*t
      s  = 1e6 if t == 0.0 else 1.0/t
      E  = self.calcLame(n, p, s, signm, signn)
      return 1.0 / (E*E*sqrt(1.0 - k2*t2)*sqrt(1.0 - h2*t2))
    return integrate(integrand, 0.0, 1.0/l, N)

  def calcIDerivative(self, n, p, l, signm = 1, signn = 1):
    '''Evaluate \frac{dI^p_n(l)}{dl} = \frac{-1}{(E^p_n(l))^2 \sqrt{l^2 - k^2}\sqrt{l^2 - h^2}}'''
    l  = float(l)
    l2 = l*l
    k2 = self.k2
    h2 = self.h2
    E  = self.calcLame(n, p, l, signm, signn)
    return -1.0 / (E*E*sqrt(l2 - k2)*sqrt(l2 - h2))

  def calcNormalization(self, n, p):
    '''mathcalI1  0.6225, 3.9913, 0.6992, 1.9596
       Imn       -1.3919, 0.3931, 1.5634, 0.6870
       alpha     -0.0973, 1.2390'''
    h  = float(self.h)
    h2 = float(self.h2)
    k  = float(self.k)
    k2 = float(self.k2)
    N  = 10000
    # The four integrals making up Romain (51)
    I1 = integrateMidpoint(lambda l: self.calcLame(n, p, l)**2        / sqrt((l**2 - h2)*(k2 - l**2)), h, k, N)
    I2 = integrateMidpoint(lambda l: self.calcLame(n, p, l)**2 * l**2 / sqrt((l**2 - h2)*(k2 - l**2)), h, k, N)
    I3 = integrateMidpoint(lambda l: self.calcLame(n, p, l)**2        / sqrt((h2 - l**2)*(k2 - l**2)), 0, h, N)
    I4 = integrateMidpoint(lambda l: self.calcLame(n, p, l)**2 * l**2 / sqrt((h2 - l**2)*(k2 - l**2)), 0, h, N)
    # The basic elliptic integrals Romain (53)
    #   He has an error in the equation, the prefactor should be h/2
    I20 = 0.5*h*integrateMidpoint(lambda Lambda: 1.0    / (sqrt(1 - Lambda)*sqrt(h2*Lambda + (k2 - h2))*sqrt(-Lambda)), 0.0, 1.0 - k2/h2, N)
    I21 = 0.5*h*integrateMidpoint(lambda Lambda: Lambda / (sqrt(1 - Lambda)*sqrt(h2*Lambda + (k2 - h2))*sqrt(-Lambda)), 0.0, 1.0 - k2/h2, N)
    I30 = 0.5*h*integrateMidpoint(lambda Lambda: 1.0    / (sqrt(1 - Lambda)*sqrt(h2*Lambda + (k2 - h2))*sqrt( Lambda)), 0.0, 1.0, N)
    I31 = 0.5*h*integrateMidpoint(lambda Lambda: Lambda / (sqrt(1 - Lambda)*sqrt(h2*Lambda + (k2 - h2))*sqrt( Lambda)), 0.0, 1.0, N)
    # Solve system for coefficients
    matrix = np.matrix([[I20, I21], [I30, I31]])
    alpha, beta = np.linalg.solve(matrix, [I1, I3])
    A,     B    = np.linalg.solve(matrix, [I2, I4])
    # Romain (54)
    #   The factor 8 is from Dassios (see discussion in Deng), since we integrate over the whole ellipsoid rather than just one octant
    gamma = 8 * (pi/2.0)*(alpha*B - beta*A)
    return gamma

  def calcSurfaceOperatorEigenvalues(self, n, p, l, signm = 1, signn = 1):
    '''Calculate eigenvalues of the surface operator'''
    a, b, c = self.a, self.b, self.c
    I    = self.calcI(n, p, l, signm, signn)
    E    = self.calcLame(n, p, l, signm, signn)
    Eder = self.calcLameDerivative(n, p, l, signm, signn)
    ev   = (2*a*b*c*(Eder/a)*I*E - 1)/2
    return ev

class TestLame(unittest.TestCase):
  def testCoordinateTransform(self):
    '''Verify that the ellipsodial to Cartesian transformation is a bijection
    - The tolerance is 10 significant figures'''
    e   = EllipsoidalSystem(3, 2, 1)
    eps = 1.0e-10
    # Loop over octants
    for sx in [1, -1]:
      for sy in [1, -1]:
        for sz in [1, -1]:
          # Loop over brick in cartesian space
          for x in np.arange(4, 5+eps, 1.5):
            for y in np.arange(4, 5+eps, 1.5):
              for z in np.arange(4, 5+eps, 1.5):
                l,  m,  n  = e.ellipsoidalCoords(sx*x, sy*y, sz*z)
                nx, ny, nz = e.cartesianCoords(l, m, n)
                relError = [abs(sx*x - nx)/x, abs(sy*y - ny)/y, abs(sz*z - nz)/z]
                self.assertAlmostEqual(sx, nx/x, 10)
                self.assertAlmostEqual(sy, ny/y, 10)
                self.assertAlmostEqual(sz, nz/z, 10)
    return

  def getLameFormula(self, e, n, p):
    '''Get the formula text for a given Lame function E^p_n
    - The argument e is an EllipsoidalSystem'''
    formula = ''
    t, tp = e.getLameType(n, p)
    return t+'^%d_%d' % (tp, n)

  def testLameType(self):
    formulas = {1: 'K^0_1 L^0_1 M^0_1',
                2: 'K^0_2 K^1_2 L^0_2 M^0_2 N^0_2',
                5: 'K^0_5 K^1_5 K^2_5 L^0_5 L^1_5 L^2_5 M^0_5 M^1_5 M^2_5 N^0_5 N^1_5'}
    e = EllipsoidalSystem(3, 2, 1)
    for n, f in formulas.iteritems():
      formula = ' '.join([self.getLameFormula(e, n, p) for p in range(2*n+1)])
      self.assertEqual(f, formula)
    return

  def testI(self):
    '''Using results from Dassios, test the computation of I^p_n for n = 0, 1, 2'''
    e = EllipsoidalSystem(3, 2, 1)
    a = e.a
    b = e.b
    c = e.c
    h = e.h
    k = e.k
    l = a
    rootSum            = sqrt((a**4 - b**2*c**2) + (b**4 - a**2*c**2) + (c**4 - a**2*b**2))
    DassiosLambda      = (1/3.)*(a**2+b**2+c**2) + (1/3.)*rootSum
    DassiosLambdaPrime = (1/3.)*(a**2+b**2+c**2) - (1/3.)*rootSum
    # Dassios D1 error
    lhs = 3 * (DassiosLambda + DassiosLambdaPrime)
    rhs = 2 * (a**2 + b**2 + c**2)
    self.assertAlmostEqual(lhs, rhs)
    # Dassios D2 error
    lhs = 3 * DassiosLambda * DassiosLambdaPrime
    rhs = a**2*b**2 + a**2*c**2 + b**2*c**2;
    self.assertAlmostEqual(lhs, rhs)
    # Dassios D3 error
    lhs = ((-1)*(b**2-c**2)*(DassiosLambda-a**2)) + ((-1)**2*k**2*(DassiosLambda-b**2)) + ((-1)**3*h**2*(DassiosLambda-c**2))
    rhs =  ((-1)*(b**2-c**2)*(DassiosLambdaPrime-a**2)) + ((-1)**2*k**2*(DassiosLambdaPrime-b**2)) + ((-1)**3*h**2*(DassiosLambdaPrime-c**2))
    self.assertAlmostEqual(lhs, 0.0)
    self.assertAlmostEqual(rhs, 0.0)
    # Dassios D4 error
    lhs = ((-1)**1*a**2*(b**2-c**2)*(DassiosLambda-a**2)) + ((-1)**2*b**2*k**2*(DassiosLambda-b**2)) + ((-1)**3*c**2*h**2*(DassiosLambda-c**2))
    rhs = ((-1)**1*a**2*(b**2-c**2)*(DassiosLambdaPrime-a**2)) + ((-1)**2*b**2*k**2*(DassiosLambdaPrime-b**2)) + ((-1)**3*c**2*h**2*(DassiosLambdaPrime-c**2))
    analytical = h**2*k**2*(b**2-c**2);
    self.assertAlmostEqual(lhs, analytical)
    self.assertAlmostEqual(rhs, analytical)
    # Dassios D5 error
    alpha = np.array([a, b, c])
    lhs = sum(alpha*alpha / (alpha*alpha - DassiosLambda))
    rhs = sum(alpha*alpha / (alpha*alpha - DassiosLambdaPrime))
    self.assertAlmostEqual(lhs, 3)
    self.assertAlmostEqual(rhs, 3)
    # Dassios D6 error
    anal1 = (-1)**(1+1)*h**2*k**2*(b**2-c**2);
    num1  = 3*(b**2-c**2)*(DassiosLambda - a**2)*(DassiosLambdaPrime-a**2);
    anal2 = (-1)**(2+1)*h**2*k**2*(b**2-c**2);
    num2  = 3*k**2*(DassiosLambda - b**2)*(DassiosLambdaPrime-b**2);
    anal3 = (-1)**(3+1)*h**2*k**2*(b**2-c**2);
    num3  = 3*h**2*(DassiosLambda - c**2)*(DassiosLambdaPrime-c**2);
    self.assertAlmostEqual(num1, anal1)
    self.assertAlmostEqual(num2, anal2)
    self.assertAlmostEqual(num3, anal3)
    # Calculate I^p_n
    nmax = 2
    I    = []
    for n in range(nmax+1):
      for p in range(2*n+1):
        I.append(e.calcI(n, p, l))
    # Dassios D7: their h_3 = our h and their h_2 = our k 
    analyticalSumTest1 = 1.0/(l*sqrt(l**2-h**2)*sqrt(l**2-k**2))
    numericalSumTest1  = sum(I[1:4])
    self.assertAlmostEqual(numericalSumTest1, analyticalSumTest1, 3)
    # Dassios D8: their alpha1 = our a, their alpha2 = our b, their alpha3 = our c
    analyticalSumTest2 = I[0] - (l**2-a**2)/(l*sqrt(l**2-h**2)*sqrt(l**2-k**2));
    numericalSumTest2 = a**2*I[1] + b**2*I[2] + c**2*I[3]
    self.assertAlmostEqual(numericalSumTest2, analyticalSumTest2, 3)
    # Dassios D9: their Lambda = our DassiosLambda, their LambdaPrime = our DassiosLambdaPrime
    analyticalSumTest3 = 1/(2*(DassiosLambda-a**2+l**2)*l*sqrt(l**2-h**2)*sqrt(l**2-k**2)) - (1.0/2.0)*(I[1]/(DassiosLambda-a**2) + I[2]/(DassiosLambda-b**2) + I[3]/(DassiosLambda-c**2))
    numericalSumTest3 = I[4]
    self.assertAlmostEqual(numericalSumTest3, analyticalSumTest3, 3)
    # Dassios D10: their Lambda = our DassiosLambda, their LambdaPrime = our DassiosLambdaPrime
    analyticalSumTest4 = 1/(2*(DassiosLambdaPrime-a**2+l**2)*l*sqrt(l**2-h**2)*sqrt(l**2-k**2)) - (1.0/2.0)*(I[1]/(DassiosLambdaPrime-a**2) + I[2]/(DassiosLambdaPrime-b**2) + I[3]/(DassiosLambdaPrime-c**2))
    numericalSumTest4 = I[5]
    self.assertAlmostEqual(numericalSumTest4, analyticalSumTest4, 3)
    # Dassios D11: their h1**2 = our (b**2-c**2)
    analyticalSumTest5 = (1.0/h**2) * (I[2]-I[1])
    numericalSumTest5  = I[6]
    self.assertAlmostEqual(numericalSumTest5, analyticalSumTest5)
    # Dassios D12: their h1**2 = our (b**2-c**2)
    analyticalSumTest6 = (1.0/k**2) * (I[3]-I[1])
    numericalSumTest6  = I[7]
    self.assertAlmostEqual(numericalSumTest6, analyticalSumTest6)
    # Dassios D13: their h1**2 = our (b**2-c**2)
    analyticalSumTest7 = (1.0/(b**2-c**2)) * (I[3]-I[2])
    numericalSumTest7  = I[8]
    self.assertAlmostEqual(numericalSumTest7, analyticalSumTest7)
    return

  def testNormalization(self):
    '''Check calculated \gamma^p_n against analytic results for n = 0, 1, 2'''
    a = 3
    b = 2
    c = 1
    e = EllipsoidalSystem(a, b, c)
    # Dassios (B14)
    firstTerm    = (a**2 + b**2 + c**2)/3.0
    secondTerm   = sqrt((a**4 - b**2*c**2) + (b**4 - a**2*c**2) + (c**4 - a**2*b**2))/3.0
    LambdaD      = firstTerm + secondTerm
    LambdaDprime = firstTerm - secondTerm
    # Dassios (B16)-(B20)
    hx = sqrt(b**2 - c**2)
    hy = e.k
    hz = e.h
    analytic = [[4*pi],
                [4*pi/3 * hy**2*hz**2, 4*pi/3 * hx**2*hz**2, 4*pi/3 * hx**2*hy**2],
                [-8*pi/5 * (LambdaD - LambdaDprime)*(LambdaD      - a**2)*(LambdaD      - b**2)*(LambdaD      - c**2),
                  8*pi/5 * (LambdaD - LambdaDprime)*(LambdaDprime - a**2)*(LambdaDprime - b**2)*(LambdaDprime - c**2),
                  4*pi/15 *hx**2*hy**2*hz**4,
                  4*pi/15 *hx**2*hy**4*hz**2,
                  4*pi/15 *hx**4*hy**2*hz**2]]
    for n in range(0, 3):
      for p in range(2*n+1):
        value = analytic[n][p]
        error = e.calcNormalization(n, p) - value
        self.assertAlmostEqual(error/value, 0.0, 1)
    return

  def testSurfaceOperatorEigenvalues(self):
    '''This tests the eigenvalues of the surface operator against analytic answers for n = 1'''
    e = EllipsoidalSystem(3, 2, 1)
    a,  b,  c  = e.a, e.b, e.c
    a2, b2, c2 = a*a, b*b, c*c
    l = a
    n = 1
    # Get analytic solutions
    analytic = []
    N = 50000
    L = 1.0e3
    # Integrals are from Ritter, need to transform integrals to finite interval
    integral = integrate(lambda s: 1.0 / ((s + a2)*sqrt((s + a2)*(s + b2)*(s + c2))), 0, L, N)
    analytic.append((a*b*c * integral - 1.0)/2)
    integral = integrate(lambda s: 1.0 / ((s + b2)*sqrt((s + a2)*(s + b2)*(s + c2))), 0, L, N)
    analytic.append((a*b*c * integral - 1.0)/2)
    integral = integrate(lambda s: 1.0 / ((s + c2)*sqrt((s + a2)*(s + b2)*(s + c2))), 0, L, N)
    analytic.append((a*b*c * integral - 1.0)/2)
    for p in range(2*n+1):
      ev = e.calcSurfaceOperatorEigenvalues(n, p, l)
      self.assertAlmostEqual(ev, analytic[p], 3)
    return

if __name__ == '__main__':
  unittest.main()
