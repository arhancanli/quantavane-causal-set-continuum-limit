"""The joint term with coth(theta) different from 1, in flat space, floating point. W(xi) = vol{y in M : y+xi in M} is exact, and
the mean action is S = (4/sqrt 6) rho^{1/2} [W(0) - rho int_C W(xi) f(rho c0 tau^4) dxi], in units of l_p^{-2}. Three regions:
  interval   J^+(0) n J^-(q), height 1                                            limit pi     (joint null/null)
  cone       the future of a point up to {t = 1}                                  limit 4 pi   (joint null/spacelike)
  cap        between {t = b y_1} and a paraboloid, both spacelike, transversal    limit int coth(theta) dA, coth from 1.19 to 1.59
usage: python3 joint.py            the three limits
       python3 joint.py control    the cap against the area of its joint without the factor coth: must disagree"""
import math, sys
import numpy as np

control = len(sys.argv) > 1 and sys.argv[1] == 'control'
c0 = math.pi/24
f = lambda s: (1-9*s+8*s*s-4/3*s**3)*np.exp(-s)
gx, gw = np.polynomial.legendre.leggauss(40)
def comp(a, b, n):                                             # composite Gauss nodes, n panels
    e = np.linspace(a, b, n+1); h = np.diff(e)/2; m = (e[1:]+e[:-1])/2
    return (m[:, None]+h[:, None]*gx).ravel(), (h[:, None]*gw).ravel()
def S(W0, W, smax, rho, angle=False):                          # W(s,k,mu), xi = (s, k n), mu = n_1
    lam = (60/(rho*c0))**.5                                    # null coordinates v = s+k, u = s-k, uv = tau^2; f is negligible for rho c0 (uv)^2 > 60
    lv, wv = comp(math.log(1e-7), math.log(2*smax), 26); v = np.exp(lv); wv = wv*v
    xs, ws = comp(0, 1, 5); um = np.minimum(v, lam/v)
    u = um[:, None]*xs**2; wu = um[:, None]*2*xs*ws; s = (u+v[:, None])/2; k = (v[:, None]-u)/2
    F = f(rho*c0*(u*v[:, None])**2)
    A = sum(w/2*W(s, k, m) for m, w in zip(gx, gw)) if angle else W(s, k, 0.)
    return 4/math.sqrt(6)*rho**.5*(W0-rho*np.sum(wv[:, None]*wu*2*math.pi*k*k*F*A))
pos = lambda x, p: np.where(x > 0, np.abs(x), 0.)**p
def W_interval(s, k, m): return c0*np.where(1-s > k, (1-s)**2-k*k, 0.)**2
def W_cone(s, k, m): return math.pi/3*pos(1-s, 4)
# cap: 0 < t - b y_1 < H - m r^2/2 after completing the square
m0, b, H = .4, .2, .6
C = 8*math.pi/15*(2/m0)**1.5
def W_cap(s, k, mu): return C*pos(H-s+b*k*mu, 2.5)
# the joint is an ellipsoid; integral of coth(theta) dA and of dA, directly on the surface
R = (2*H/m0)**.5; qa = b*gx; qb = b*gx-m0*R; E = 1-b*b*(1-gx*gx)
coth = (E-qa*qb)/(np.sqrt(E)*np.abs(qa-qb)); dA = np.sqrt(E)*R*R
withcoth, area = 2*math.pi*np.sum(gw*coth*dA), 2*math.pi*np.sum(gw*dA)
print('cap: coth(theta) from %.3f to %.3f, int coth dA = %.4f, area = %.4f' % (coth.min(), coth.max(), withcoth, area))
lim = np.array([math.pi, 4*math.pi, withcoth]); out = []
for rho in (1e4, 1e6, 1e8):
    out.append(np.array([S(c0, W_interval, 1., rho), S(math.pi/3, W_cone, 1., rho), S(C*H**2.5, W_cap, H/(1-b), rho, True)]))
    print('rho %.0e   interval %.4f (limit %.4f)   cone %.4f (limit %.4f)   cap %.4f (limit %.4f)' % (rho, *np.stack([out[-1], lim], 1).ravel()))
if control:
    good = abs(out[-1][2]-area) > 10
    print('RESULT joint control: the area without coth(theta) is not the limit, as it must be' if good else 'RESULT joint control FAILED')
else:
    err = [np.abs(a-lim) for a in out]; good = all((err[i+1] < err[i]/4).all() for i in (0, 1)) and (err[2] < .02).all()
    print('RESULT joint: all three errors shrink by more than 4 for each factor 100 in rho' if good else 'RESULT joint FAILED')
sys.exit(0 if good else 1)
