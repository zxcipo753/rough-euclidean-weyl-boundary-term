#!/usr/bin/env python3
"""Finite exact checks for the sharp Weyl count on rough Euclidean domains."""
from fractions import Fraction as F
from math import factorial
from typing import NamedTuple
import sys


def check(test, why):
    if not test:
        raise AssertionError(why)


class C(NamedTuple):
    """Rational complex number with exact arithmetic."""
    re: F
    im: F = F(0)

    @staticmethod
    def of(z):
        return z if isinstance(z, C) else C(F(z))

    def __add__(self, z):
        z = C.of(z)
        return C(self.re + z.re, self.im + z.im)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.re, -self.im)

    def __sub__(self, z):
        return self + (-C.of(z))

    def __rsub__(self, z):
        return C.of(z) - self

    def __mul__(self, z):
        z = C.of(z)
        return C(self.re*z.re - self.im*z.im, self.re*z.im + self.im*z.re)

    __rmul__ = __mul__

    def bar(self):
        return C(self.re, -self.im)

    def inv(self):
        norm = self.re**2 + self.im**2
        return C(F(self.re)/norm, -F(self.im)/norm)

    def __truediv__(self, z):
        return self * C.of(z).inv()

    def __pow__(self, n):
        if n < 0:
            return self.inv() ** (-n)
        a = C.of(1)
        for _ in range(n):
            a = a * self
        return a


I = C(F(0), F(1))
one = C.of(1)
zero = C.of(0)


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), zero)


def mul(a, b):
    return tuple(tuple(dot(row, col) for col in zip(*b)) for row in a)


def transpose(a):
    return tuple(zip(*a))


def adj(a):
    return tuple(tuple(x.bar() for x in row) for row in transpose(a))


def plus(a, b):
    return tuple(tuple(x+y for x, y in zip(u, v)) for u, v in zip(a, b))


def scale(q, a):
    return tuple(tuple(x*q for x in row) for row in a)


def det(a):
    return a[0][0]*a[1][1] - a[1][0]*a[0][1]


def inv(a):
    ((x, y), (z, w)) = a
    return scale(det(a).inv(), ((w, -y), (-z, x)))


def pull(a, b):
    return mul(transpose(b), mul(a, b))


def imag(a):
    return scale((2*I).inv(), plus(a, scale(-1, adj(a))))


def optics():
    eye = ((one, zero), (zero, one))
    f = ((one, one), (zero, one))
    kick = ((one, zero), (C.of(-2), one))
    b = mul(kick, f)
    check(mul(b, b) == scale(-1, eye), "second iterate")
    check(mul(mul(b,b), mul(b,b)) == eye, "fourth iterate")
    # Two transverse coordinates, a non-diagonal complex Hessian.
    a = ((I+1, C.of(F(1,3))), (C.of(F(1,3)), 2*I-1))
    H = ((C.of(-2), C.of(1)), (C.of(1), C.of(F(2,3))))
    for length in (F(2,5), F(5,4), F(9,2)):
        n = inv(plus(eye, scale(length, a)))
        M = mul(a, n)
        check(M == transpose(M), "symmetric transported curvature")
        check(imag(M) == mul(adj(n), mul(imag(a), n)), "positive imaginary part")
        # Differentiate the explicit two-dimensional quotient, without
        # differentiating the inverse or using the Riccati equation.
        tr, delta = a[0][0]+a[1][1], det(a)
        den = one + tr*length + delta*length**2
        num = plus(a,scale(length*delta,eye))
        check(M == scale(den.inv(),num), "closed transport formula")
        deriv = plus(scale(delta/den,eye),
                     scale(-(tr+2*length*delta)/(den**2),num))
        check(deriv == scale(-1,mul(M,M)), "Riccati derivative")
        for p, q in ((F(0),F(1)), (F(3,5),F(4,5)), (F(-12,13),F(5,13))):
            check(p*p + q*q == 1 and q > 0, "transverse unit vector")
            # Directions (p,0,-q), (p,0,q) and orthonormal transverse frames.
            lm = ((C.of(q),zero),(zero,one))
            lp = ((C.of(-q),zero),(zero,one))
            Mp = pull(plus(pull(M,lm),scale(-2*q,H)),inv(lp))
            check(plus(pull(M,lm),scale(-q,H)) ==
                  plus(pull(Mp,lp),scale(q,H)), "wall phase matching")
            check(det(imag(Mp)).re > 0 and imag(Mp)[0][0].re > 0, "positive width")
            defect = C(F(2,3), F(-5,7))
            check((-I*q)*(defect/(I*q)) + defect == zero, "Neumann correction sign")
            a = Mp
    print("PASS  repeated chord, 3 transports and 9 curved-wall phase matches")


def geometry_and_scales():
    for j in (1, 2, 5, 11):
        t = F(1, 2**j)
        for K in (F(0), F(1,4), F(1), F(17)):
            w = t / (40*(1+K))
            shift = 5*(1+K)*w
            check(shift > 4*w*(1+K) and shift < t/4, "clearance and shift size")
        for d in (2,3,5,9):
            h, r = t*t, t
            R, m = 1/h, d-1
            check(r**d/(r*R)**m == r*R**(-m), "cap normalization")
            check(r**4/h**2 == 1 and h/r == r and r*r/h == 1, "beam powers")
    # A square pyramid is not a simple three-facet cone.
    normals = ((1,0,1),(-1,0,1),(0,1,1),(0,-1,1))
    for i,n in enumerate(normals):
        v = (-n[0],-n[1],1)
        check(all(dot(w, v).re > 0 if j!=i else dot(w,v) == zero
                  for j,w in enumerate(normals)), "active facet")
    check(tuple(x+y for x,y in zip(*normals[:2])) ==
          tuple(x+y for x,y in zip(*normals[2:])), "dependence")
    print("PASS  16 chart margins, packet and cap scales, nonsimple cone")


def repetitions():
    # The real Cesaro average over one complete cycle of partial sums.
    for w in (-one, I, -I):
        acc = zero
        partial = zero
        for j in range(4):
            check(partial == w*(one-w**j)/(one-w), "geometric partial sum")
            acc += partial
            partial += w**(j+1)
        check(acc.re/4 == F(-1,2) and partial == zero, "cycle average")
    # Nontrivial symplectic loop: four identical unit flights and kicks.
    # The complex slope returns, even though the intermediate widths change.
    for z0 in (I, I+1, 2*I-F(1,3)):
        z = z0
        product = one
        for _ in range(4):
            flight = one+z
            product *= flight
            z = z/flight-2
            check(z.im > 0, "positive width after kick")
        check(z == z0 and product == one, "determinant along the loop")
        # For a two-kick subpath the linear map is -Id. Composing with
        # O=-1 on both position and angle closes this algebraic model.
        first = one+z0
        second = one+(z0/first-2)
        check(first*second == -one and (first*second).inv() == I**2
              and I**4 == one, "orientation-reversing identification")
    # All length coefficients through the first surviving repetition.
    for p in (0, 1, 3, 6, 9):
        end = 4 * 2**p
        atoms = [(1, w, 1) for w in (one,-one,I,-I)]
        atoms += [(4*2**k,-one,4*2**k) for k in range(p)]
        coeff = [zero]*(end+1)
        for length,w,mass in atoms:
            for j in range(1,end//length+1):
                coeff[j*length] += mass*(w**(j % 4))
        check(not any(x != zero for x in coeff[1:end])
              and coeff[end] == C.of(end), "finite cancellation cascade")
    for w in (-one,I,-I):
        check((w/(1-w)).re == F(-1,2), "real part at the Abel limit")
    print("PASS  phase averages, 3 linear return products, 5 cancellation examples")


def boundary_models():
    for lam in (F(-3),F(0),F(2,3)):
        for slope in (F(-2),F(0),F(3,5),F(4)):
            tangent = (1+lam*slope,slope)
            normal = (slope,-1-lam*slope)
            check(dot(normal,tangent) == zero and dot(normal,(lam,1)) == -one,
                  "oriented normal in oblique coordinates")
        for p,q in ((F(3,5),F(4,5)), (F(-12,13),F(5,13))):
            theta,vertical = F(5,13)-p, F(12,13)
            D = lam*theta + vertical-q
            check((p+theta)**2 + vertical**2 == 1, "unit outgoing covector")
            for u,v in ((F(3,11),F(-2,7)), (F(0),F(1,5))):
                f = lambda x: x*x/3 + abs(x)/5
                X = lambda x: (x+lam*f(x),f(x))
                diff = tuple(a-b for a,b in zip(X(u),X(v)))
                check(dot(diff,(theta,vertical-q)) ==
                      C.of((u-v)*theta+(f(u)-f(v))*D), "wall phase difference")
    print("PASS  12 oblique normals and 12 phase differences")


def band_and_gap():
    # Four Neumann frequencies, including a double one and a high mode.
    # The rows of a rational reflection mix the low and high coordinates.
    def pair(x,y):
        return sum(a*b for a,b in zip(x,y))
    trials = 0
    for R in (4,16,64):
        K = 10
        energy = (0,R**2,R**2,((K+1)*R)**2)
        trace = (F(1,4),F(1,3),F(-1,4),3*R)
        for a in (F(1,10), F(1,2), F(9,10)):
            delta = (1+a)/2
            tau = (delta-a)/4
            C0 = 1+1/tau
            check(sum(F(t*t)/(1+a*e) for t,e in zip(trace,energy)) <= 1,
                  "form bound for rank-one perturbation")
            check((1+tau)*(a+F(1,(K*R)**2)) < delta*(1-F(1,K*K)),
                  "absorption of high frequencies")
            for z in ((1,2,-3,4),(-3,4,1,-2),(4,0,0,3)):
                rows = [tuple(F(i==j)-F(2*x*y,pair(z,z)) for j,y in enumerate(z))
                        for i,x in enumerate(z)]
                check(all(pair(x,y)==(i==j) for i,x in enumerate(rows)
                          for j,y in enumerate(rows)), "orthonormal family")
                for J in (2,3):
                    kinetic = sum(sum(e*x*x for e,x in zip(energy,row))
                                  for row in rows[:J])
                    high = sum(row[-1]**2*(energy[-1]-R*R) for row in rows[:J])
                    low = sum(pair(row[:-1],trace[:-1])**2 for row in rows[:J])
                    full = sum(pair(row,trace)**2 for row in rows[:J])
                    check(kinetic-sum(energy[:J]) >= high, "occupation at a jump")
                    check(low <= pair(trace[:-1],trace[:-1]), "Bessel bound")
                    check(full <= C0*low+delta*high, "high/low splitting")
                    check(delta*kinetic-full >= delta*sum(energy[:J])
                          - C0*pair(trace[:-1],trace[:-1]), "sum of gaps")
                    trials += 1
    check(trials == 54, "band tests")
    # Direct lattice enumeration with and without equality at the cutoff.
    for b in (1,2):
        for R in (0,1,2,3,4,5,8,13):
            for strict in (True,False):
                def count(start):
                    return b*sum((b*n)**2+k*k <= R*R-int(strict)
                                 for n in range(start,R+1)
                                 for k in range(start,R+1))
                expected = b*(R//b + R + 1)
                if strict:
                    expected = b*((R-1)//b + R) if R else 0
                check(count(0)-count(1)==expected, "physical sides and cutoff")
    print("PASS  54 finite Robin comparisons and 32 slit endpoint counts")


def resolvent():
    # Formal one-variable Taylor coefficients at a nonreal squared frequency.
    # A rank-one boundary constraint gives the Schur-complement sign.
    for R in (2, 5, 13):
        z = (R + I)**2
        for s in (-1,0,2):
            k = R+s
            for d in range(2,10):
                for n in (d//2,d//2+1,d+2):
                    lhs = (k*k-z)**(-n) * (R**n)
                    rhs = (s-I)**(-n) * (C.of(R)/(2*R+s+I))**n
                    check(lhs == rhs, "squared frequency factorization")
                    raw = C.of(s*(2+F(s,R))+F(1,R))-2*I
                    check(lhs.im == (raw**(-n)).im and 2*n+2>d,
                          "imaginary part and dimension")
                    if n == 1:
                        check(lhs.im == 2/(raw.re**2+4), "Poisson kernel sign")
                    for shift in (F(-1,2), F(2,3)):
                        m = d-1
                        U, u = R+shift, s-shift
                        # One atom of physical mass 1, using both normalizations.
                        physical = (k*k-(U+I)**2)**(-n) * U**(n-m)
                        kernel = (C.of(u*(2+u/U)+1/U)-2*I)**(-n)
                        translated = kernel * (U/R)**(-m) * F(1,R**m)
                        check(physical == translated, "shifted signed measure")
        # In a real symmetric 2 by 2 block matrix, constrain the last
        # coordinate to zero. Check derivatives of the correction through
        # order six by formal series division, independently of inversion.
        a,b,c = C.of(3), C.of(1), C.of(7)
        A = ((a-z,b),(b,c-z))
        B = inv(A)
        powers = [B]
        for _ in range(6):
            powers.append(mul(powers[-1],B))
        coeff = []
        for j in range(7):
            num = sum((powers[k][0][1]*powers[j-k][1][0] for k in range(j+1)),zero)
            tail = sum((powers[k][1][1]*coeff[j-k] for k in range(1,j+1)),zero)
            coeff.append((num-tail)/B[1][1])
            check((a-z)**(-j-1) - powers[j][0][0] == -coeff[j],
                  "derivative of layer subtraction")
    print("PASS  216 rescalings, 432 shifted atoms, 21 finite layer coefficients")


def obstructions():
    for n in (1,2,7,31,61):
        area = sum(F(j*j)*(2*j+1) for j in range(n))
        check(area == F(n**4,2)-F(2*n**3,3)+F(n,6), "staircase integral")
        count = sum(2*j-1 for j in range(1,n+1))
        check(F(count - n*n + n,n) == 1 and count-(n-1)**2 == 2*n-1,
              "staircase jump discrepancy")
    # For rational alpha the exponents below are integers.
    # Compare the n=6 main amplitude with all earlier Lipschitz errors
    # and a geometric bound on the later amplitude variation.
    for a,b in ((1,2),(1,3),(2,3),(3,4)):
        n = 6
        main = F(1,2**(factorial(n)*a//b))
        low = sum(F(8 * 2**((factorial(k)*(b-a)+b-1)//b),2**factorial(n))
                  for k in range(2,n))
        high = F(4,2**(factorial(n+1)*a//b))
        check(low + high < main/4, "lacunary variation bound")
    print("PASS  5 staircase endpoints and 4 lacunary scale bounds")


if __name__ == "__main__":
    check(sys.version_info >= (3, 8), "Python 3.8 or newer")
    geometry_and_scales()
    optics()
    repetitions()
    boundary_models()
    band_and_gap()
    resolvent()
    obstructions()
    print("Finite exact checks only. The PDE and null-set proofs are analytic.")

