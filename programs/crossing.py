"""Theorems 1 and 2 in floating point on R x RP^3 with the metric -dt^2 + (round metric of radius 1), R = 6.
Two sheets of each light cone cross at distance pi/2; there are no conjugate points in the range that is used.
Volume of an interval, exact on R x S^3 before the antipode: V1(T,L) = pi [d^2/2 + L d - L (cos L - cos T)/sin L], d = T-L >= 0.
On RP^3: V = V1(T,L) + V1(T,pi-L) - overlap, leading overlap pi U1^2 U2^2/4 (two ends).
Three numbers, phi a function of t only:
  far    B phi(x) for phi supported only near the crossing            limit 0
  all    B phi(x) for phi = 1 near x, support across the crossing     limit -R/2 = -3
  slab   mean action of 0 < t < 2.2, for each unit of 3-volume        limit (1/2) R 2.2 = 6.6
usage: python3 crossing.py            the kernel with four layers
       python3 crossing.py five       the kernel with five layers and its normalisation (4/3, -6), same limits
       python3 crossing.py control    a kernel with P(1) != 0: the far part must grow like rho^(1/2)"""
import sys
import numpy as np

mode = sys.argv[1] if len(sys.argv) > 1 else 'four'
def f(s):
    if mode == 'control': return (-1/3+2/3*s)*np.exp(-s)       # P(z) = (2/3)(z-1/2)
    if mode == 'five': return -6*(1-151/9*s+247/9*s*s-32/3*s**3+28/27*s**4)*np.exp(-s)
    return (1-9*s+8*s*s-4/3*s**3)*np.exp(-s)
local = -4/3 if mode == 'five' else 1
xg, wg = np.polynomial.legendre.leggauss(24)

def V1(L, d):                                                  # Taylor series in d for small d, to avoid cancellation
    ex = d*d/2+L*d-L*2*np.sin(L+d/2)*np.sin(d/2)/np.sin(L)
    c = np.cos(L)/np.sin(L)
    se = d*d/2*(1-L*c)+L*d**3/6+L*c*d**4/24-L*d**5/120-L*c*d**6/720+L*d**7/5040
    return np.pi*np.where(d < .3, se, ex)
def bump(t, a, b):                                             # smooth, 1 for t < a, 0 for t > b
    u = np.clip((t-a)/(b-a), 1e-9, 1-1e-9); A = np.exp(-1/u); B = np.exp(-1/(1-u)); return B/(A+B)
T0 = 2.2
PH = (lambda t: bump(t, 1.9, 2.4)*(1-bump(t, .9, 1.4)), lambda t: bump(t, 1.9, 2.4), lambda t: np.clip(T0-t, 0, None))
def panels(edges):
    e = np.asarray(edges); h = np.diff(e)/2; return (e[:-1, None]+h[:, None]*(1+xg)).ravel(), (h[:, None]*wg).ravel()

def E(rho):                                                    # rho^{3/2} int phi f(rho V) for the three functions
    tot = np.zeros(3); s = rho**-.5
    Le = np.unique(np.concatenate([[0], np.geomspace(.2*rho**-.25, .3, 22), np.linspace(.3, 1.2, 8),
                                   np.pi/2-np.geomspace(.4, .2*s, 22), [np.pi/2]]))
    L, wL = panels(Le)
    for Li, wi in zip(L, wL):
        c = np.pi/2*(1-Li/np.tan(Li)); w = min(1/np.sqrt(rho*c), 2.4)      # width in d; V >= c d^2, V >= pi d^4/24
        k = np.pi-2*Li                                         # the second sheet opens at d = k
        top = min(7*w, 4.5*rho**-.25, 2.45-Li)
        if top <= 0: continue
        ed = np.linspace(0, top, 7)
        if 0 < k < top:
            ed = np.unique(np.concatenate([np.linspace(0, k, 1+int(np.ceil(6*k/top))), np.linspace(k, top, 1+int(np.ceil(6*(top-k)/top)))]))
        d, wd = panels(ed); d2 = np.clip(d-k, 0, None)
        V = V1(Li, d)+np.where(d2 > 0, V1(np.pi-Li, d2), 0)-np.pi/4*d**2*d2**2*(d2 > 0)
        g = wd*f(rho*V); tot += wi*4*np.pi*np.sin(Li)**2*np.array([np.dot(g, p(Li+d)) for p in PH])
    return rho**1.5*tot

out = []
for r in (1e4, 1e5, 1e6):
    a = 4/np.sqrt(6)*(E(r)-local*np.sqrt(r)*np.array([0, 1, T0])); out.append(a*np.array([1, 1, -1]))
    print('rho %.0e   far %.5f (limit 0)   all %.5f (limit -3)   slab %.5f (limit 6.6)' % (r, *out[-1]))
err = [np.abs(a-np.array([0, -3, 3*T0])) for a in out]
if mode == 'control':
    q = [out[i+1][0]/out[i][0] for i in (0, 1)]; good = all(abs(x-10**.5) < .1 for x in q)
    print('ratios of the far part for a factor 10 in rho: %.3f %.3f (sqrt 10 = 3.162)' % tuple(q))
    print('RESULT crossing control: far part grows like rho^(1/2), as it must' if good else 'RESULT crossing control FAILED')
else:
    good = all((err[i+1] < err[i]/2).all() for i in (0, 1))
    print('RESULT crossing %s layers: all three errors shrink by more than 2 for each factor 10 in rho' % mode if good else 'RESULT crossing FAILED')
sys.exit(0 if good else 1)
