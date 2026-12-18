"""Rational outward enclosures, Python standard library only. Run without -O."""
from fractions import Fraction as Q
from math import isqrt, factorial
# Basic interval operations adapted from our PC-90334 check.py (see README).

if not __debug__:
    raise RuntimeError("Enable assertions")
B = 10**40


def iv(t):
    return t if isinstance(t, I) else I(t)


class I:
    def __init__(self, a, b=None):
        self.l = Q(Q(a)*B // 1, B)
        self.h = -Q(-Q(a if b is None else b)*B // 1, B)
        assert self.l <= self.h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, b):
        b = iv(b)
        return I(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-iv(b))

    def __rsub__(self, b):
        return iv(b) + (-self)

    def __mul__(self, b):
        b = iv(b)
        p = [x*y for x in (self.l,self.h) for y in (b.l,b.h)]
        return I(min(p),max(p))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = iv(b)
        assert b.l > 0
        return self * I(1/b.h,1/b.l)

    def __rtruediv__(self, b):
        return iv(b)/self

    def sqrt(self):
        assert self.l >= 0
        return I(Q(isqrt(int(self.l*B*B)),B),Q(isqrt(int(self.h*B*B))+1,B))

    def __str__(self):
        n = 10**14
        return f"[{self.l*n//1}, {-(-self.h*n//1)}] e-14"


def alternating(terms):
    # Terms supplied in positive, negative order with decreasing magnitudes.
    m = sum(terms[:-1])
    assert terms[-1] < 0
    return I(m+terms[-1],m)


def atan_inv(n):
    return alternating([Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(34)])


pi = 16*atan_inv(5)-4*atan_inv(239)
assert Q("3.14159") < pi.l and pi.h < Q("3.14160")
b = I(1)/3
p = Q(1681,2025)
assert p == Q(81,100)+Q(18,900)+Q(1,8100)
k = b/10/I(2).sqrt()
alpha = Q(23,100)
x = alpha**2
exp_minus_x = alternating([(-x)**j/factorial(j) for j in range(22)])


def G(beta=I(".11"),sign=1):
    def c(u):
        v = 1/(1+u*u)
        return v.sqrt()*(I(".8")+I(".4")*b*u*v-b*b*u*u*(u*u-2)*v*v/20)

    def m(u):
        return 4/(pi*(1+u*u))

    v = 1/(1+beta*beta)
    cd = sign*k*m(beta)*(I(".8")+I(".8")*b*beta*v
                           -b*b*(1-2*v-8*beta*beta*v*v)/20)
    A = I(".64")+I(".16")*b*b+b*b*b*b/100
    M = [[A,I(".4")*c(beta),c(2*beta)/10,cd],
         [0,I(".16"),v.sqrt()/25,sign*I(".4")*k*m(0)],
         [0,0,I(".01"),sign*k*m(beta)/10],
         [0,0,0,4*k*k]]
    return [[M[min(i,j)][max(i,j)]/p for j in range(4)] for i in range(4)]


def row(n):
    w = exp_minus_x*(x**n/factorial(n))
    u = (n-x)/alpha
    v = (n*(n-1)-2*n*x+x*x)/(I(2).sqrt()*x)
    return [w,w*u*u,w*v*v,w*v]


def dot(u,v):
    assert len(u)==len(v)
    return sum(i*j for i,j in zip(u,v))


def mv(M,u):
    return [dot(r,u) for r in M]


L = 16
T = [row(i) for i in range(L)]
t = [I(3).sqrt()/2**(i+1) for i in range(L)]
v = [I(z) for z in (".683735",".43178",".60875",".019306")]
eps2 = Q(47,1728)


def test(M):
    z = mv(M,v)
    residual = [a-b1 for a,b1 in zip(t,mv(T,z))]
    w = mv(list(zip(*T)),residual)
    rr = dot(residual,residual)
    lower = (dot(residual,t)*dot(residual,t)-dot(w,mv(M,w)))/rr
    print("Rayleigh quotient",lower)
    return lower,rr,z


def certificate():
    lower,rr,z = test(G())
    assert lower.l > Q(".164834")
    # Squared-column sums over the complement of 0,...,L-1.
    tails = [1-sum(col) for col in list(zip(*T))[:3]]
    local = [1-sum(col) for col in list(zip(*T[:10]))[:3]]
    assert all(q.l >= 0 for q in local)
    assert 2*sum(local).h < Q("1.6e-13")
    print("Squared local tail sum x 2:",2*sum(local))
    assert all(q.l >= 0 and q.h < Q("1e-23") for q in tails)
    residual_tail = I(1)/2**L
    for i in range(4):
        assert z[i].l > 0
        residual_tail += z[i]*(tails[i] if i<3 else (tails[0]*tails[2]).sqrt())
    h = Q(".164835")
    cost = dot(v,z)+(rr+residual_tail*residual_tail)/h
    print("Cost",cost,"tail norm bound",residual_tail)
    assert cost.h < Q(".9999995") and h*h < eps2
    assert (h+Q("8e-7"))**2 < eps2
    for label,M in [("reverse sign",G(sign=-1)),("omit product phase",G(I(0)))]:
        print(label)
        bad,_,_ = test(M)
        assert bad.l**2 > eps2 and bad.l > 0
    print("PASS: p =",p,"; 0.164834 < distance < 0.164835 < sqrt(47/1728)")


if __name__ == "__main__":
    certificate()
