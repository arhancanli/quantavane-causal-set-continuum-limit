"""Exact checks, in rational arithmetic, of the constants of the paper (the zeros of P, Lemmas 7 and 8, the joint term, Remark 1).
usage: python3 exact.py          all identities must hold
       python3 exact.py wrong    control: one coefficient of the kernel is changed (8 -> 7), identities must fail"""
import sys
from fractions import Fraction as F

wrong = len(sys.argv) > 1 and sys.argv[1] == 'wrong'
c = [F(1), F(-9), F(8), F(-4, 3)]                              # f(s) = sum c_k s^k e^{-s}
if wrong: c[2] = F(7)

def poch(z, k):
    r = F(1)
    for i in range(k): r *= z + i
    return r

def P(z): return sum(c[k]*poch(z, k) for k in range(4))        # int_0^oo s^{z-1} f(s) ds = Gamma(z) P(z)
def dP(z): return sum(c[k]*sum(poch(z, k)/(z+i) for i in range(k)) for k in range(4))

ok = {}
ok['P(1/2) = P(1) = P(3/2) = 0'] = [P(F(j, 2)) for j in (1, 2, 3)] == [0, 0, 0]

# Lemma 8. K_j is the value at z = 1 + j/4 of (1/4) Gamma(z) P(z) int_0^1 (1/2)(1-e)^{1/2} g_j(e) e^{-2z} de
# (a zero of P against a pole of the Beta function). Beta(3/2,1-2z) = Gamma(3/2) Gamma(1-2z)/Gamma(5/2-2z).
# z = 1+h:  Gamma(-1-2h) = 1/(2h)+..., Gamma(3/2)/Gamma(1/2) = 1/2
K0 = F(1, 4)*dP(F(1))*F(1, 2)*4*F(1, 2)*F(1, 2)                # times pi
ok['K_0 = c_0 = pi/24'] = K0 == F(1, 24)
# z = 3/2+h: Gamma(z)P(z) = (1/2) sqrt(pi) P'(3/2) h; Gamma(-2-2h) = -1/(4h)+...; Gamma(-1/2) = -2 sqrt(pi); Gamma(5/2) = (3/4) sqrt(pi)
b1 = F(1, 2)*F(-1, 4)/F(-2)                                    # Beta(3/2,-2-2h) = b1/h
b2 = F(3, 4)*F(-1, 4)                                          # Beta(5/2,-2-2h) = b2/h
pre = F(1, 4)*F(1, 2)*dP(F(3, 2))*F(1, 2)*4                    # times pi^{3/2}
kQ00, kq = pre*b1, pre*b2/3                                    # K_2 = pi^{3/2} (kQ00 Q_00 + kq sum Q_ii)
ok['K_2 = (pi^{3/2}/96)(sum Q_ii - Q_00)'] = (kQ00, kq) == (F(-1, 96), F(1, 96))
ok['(4/sqrt 6) c_0^{-3/2} K_2 = 2 tr Q'] = kq > 0 and kq**2*F(24)**3*F(16, 6) == 4
ok['K_1 = 0: 5/2 - 2z = 0 at z = 5/4'] = F(5, 2)-2*F(5, 4) == 0

# Lemma 7. Second order term of the volume of a small interval, xi = (1,0,0,0); V_0 = pi/24; all integrals divided by pi
V0 = F(1, 24)
def beta(m, n):                                                # int_0^1 x^m (1-x)^n dx
    r = F(1)
    for i in range(1, n+1): r *= F(i, m+i)
    return r/(m+n+1)
a = F(1, 2)
Ap = F(4, 15)*2*a**6/6                                         # int over the interval of z_1^2
t2 = F(4, 3)*2*(a**4/4*F(1, 4)+a**6*beta(2, 3))                # the same for t^2
Bp = t2+Ap
A = F(4, 3)*a**4/4                                             # int over the far cone of z_1^2 delta(<xi-z,xi-z>/2)
coefR = F(1, 6)*Ap/V0                                          # coefficient of R <xi,xi>
coefRic = (-F(1, 6)*Bp+F(1, 6)*A)/V0                           # coefficient of Ric(xi,xi)
ok['a_2 = R <xi,xi>/180 + Ric(xi,xi)/30'] = (coefR, coefRic) == (F(1, 180), F(1, 30))
box = 8*coefR+2*coefRic                                        # box a_2 = box * R
ok['box a_2 = R/9 and -1/3 - (3/2)/9 = -1/2'] = box == F(1, 9) and -F(1, 3)-F(3, 2)*box == -F(1, 2)

# Joint term, test in 1+1 dimensions: M = triangle with top t = 0, |s| <= 1 and bottom t = -k(1-|s|).
# Phi(xi) = area{y in M : y+xi in M} is a quadratic polynomial for small future causal xi; -box Phi(0) = sum of coth(theta) = 2/k.
def clip(poly, n, d):                                          # keep n.x <= d
    out = []
    for i in range(len(poly)):
        p, q = poly[i-1], poly[i]
        fp, fq = n[0]*p[0]+n[1]*p[1]-d, n[0]*q[0]+n[1]*q[1]-d
        if (fp <= 0) != (fq <= 0):
            u = fp/(fp-fq); out.append((p[0]+u*(q[0]-p[0]), p[1]+u*(q[1]-p[1])))
        if fq <= 0: out.append(q)
    return out
def area(p): return abs(sum(p[i-1][0]*p[i][1]-p[i][0]*p[i-1][1] for i in range(len(p))))/2
res = []
for k in (F(1, 3), F(1, 2), F(4, 5)):
    hs = [((F(1), F(0)), F(0)), ((F(-1), k), k), ((F(-1), -k), k)]
    def vol(x):
        q = [(F(-9), F(-9)), (F(-9), F(9)), (F(9), F(9)), (F(9), F(-9))]
        for n, d in hs:
            q = clip(q, n, d); q = clip(q, n, d-n[0]*x[0]-n[1]*x[1])
        return area(q)
    h = F(1, 1000)
    v = lambda i, j: vol((i*h, j*h))
    vtt = (v(4, 0)-2*v(3, 0)+v(2, 0))/h**2; vss = (v(3, 1)-2*v(3, 0)+v(3, -1))/h**2
    res.append(vtt-vss == 2/k)
ok['wedge in 1+1 dimensions: -box Phi(0) = sum of coth(theta)'] = all(res)

# Remark on five layers
c5 = [F(1), F(-151, 9), F(247, 9), F(-32, 3), F(28, 27)]
def P5(z): return sum(c5[k]*poch(z, k) for k in range(5))
ok['five layers: P_5 = P (1 - 7z/9)'] = all(P5(F(z)) == P(F(z))*(1-F(7, 9)*z) for z in range(7))
ok["five layers: P_5'/P' = 2/9 at 1 and -1/6 at 3/2, factors 4/3 and -6"] = \
    (1-F(7, 9), 1-F(7, 6)) == (F(2, 9), F(-1, 6)) and F(4, 3)-6*F(2, 9) == 0 and -6*F(-1, 6) == 1

for n, b in ok.items(): print('ok  ' if b else 'BAD ', n)
good = all(ok.values())
if wrong: print('RESULT exact control: identities fail, as they must' if not good else 'RESULT exact control FAILED: nothing was noticed')
else: print('RESULT exact all identities hold' if good else 'RESULT exact FAILED')
sys.exit(0 if good != wrong else 1)
