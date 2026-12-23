"""An independent second test in floating point, with another formula for the volume and a metric that depends on time:
ds^2 = e^{2Ht}(-dt^2 + dOmega^2) on R x RP^3, H = 1/2, x at t = 0. The sheets of the light cone cross at distance pi/2.
Volume on R x S^3: V1 = (2 pi/sin L) int int sin a sin b [int_{t_y+a}^{t_x-b} e^{4Ht} dt] da db, a, b = distances from the two ends;
u = a+b in [L,T], w = a-b in [-L,L].
  (A) V1/d^2 against the leading coefficient of Theorem 3 with the conformal weight e^{4Ht}              limit 1
  (B) B phi(x) for phi supported near the crossing (limit 0) and for phi = 1 near x                      limit -R/2 = -3(1+H^2)
  (C) H = 0, M = J^-(q), cut off by {t = 0}, q at time tq: mean action                                    limit int R/2 + area of the joint
      tq = 1.2: joint of area 4 pi sin^2(1.2);  tq = 2.2 > pi/2: no joint, the light cone of q has crossings inside M
usage: python3 expanding.py            the kernel with four layers
       python3 expanding.py control    a kernel with P(1) != 0: the far part must grow like rho^(1/2)"""
import sys
import numpy as np

control = len(sys.argv) > 1 and sys.argv[1] == 'control'
xg, wg = np.polynomial.legendre.leggauss(16)
def f(s):
    return (-1/3+2/3*s)*np.exp(-s) if control else (1-9*s+8*s*s-4/3*s**3)*np.exp(-s)

def V1(L, d, H):                                               # arrays of the same shape, L in (0,pi)
    T = L+d; out = np.zeros_like(L); h = 2*H
    sh = (16,)+(1,)*L.ndim; ww = L[None]*(1+xg.reshape(sh))/2; cw = np.cosh(h*ww)*wg.reshape(sh)*L[None]
    M0 = cw.sum(0); M1 = (cw*2*np.sin(ww/2)**2).sum(0)         # int cosh(hw), int cosh(hw)(1-cos w)
    for x, w in zip(xg, wg):
        u = L+d*(1+x)/2
        g = 2*M0*np.sin(u/2)**2-M1                             # int cosh(hw)(cos w - cos u) dw
        t = 2*np.exp(-2*H*T)*np.sinh(2*H*(T-u))/(4*H) if H > 0 else T-u
        out += w*d/2*g*t
    return 2*np.pi/np.sin(L)/4*out
def panels(e):
    h = np.diff(e)/2; return (e[:-1, None]+h[:, None]*(1+xg)).ravel(), (h[:, None]*wg).ravel()
def bump(t, a, b):
    u = np.clip((t-a)/(b-a), 1e-9, 1-1e-9); A = np.exp(-1/u); B = np.exp(-1/(1-u)); return B/(A+B)

def E(rho, H, phis, Tm, ex=()):                                # rho^{3/2} int phi f(rho V) e^{4Ht} over the past of x
    s = rho**-.5
    Le = np.unique(np.concatenate([[0], np.geomspace(.2*rho**-.25, .3, 18), np.linspace(.3, 1.2, 7),
                                   np.pi/2-np.geomspace(.37, .2*s, 18), [np.pi/2], ex]))
    L, wL = panels(Le); tot = np.zeros(len(phis))
    c = np.pi/2*(1-L/np.tan(L))*np.exp(-4*H*L); w = 1/np.sqrt(rho*c)
    top = np.minimum(np.minimum(8*w, 5.5*rho**-.25*np.exp(H*L)), Tm-L); k = np.pi-2*L
    for part in (0, 1):                                        # d in [0, min(k,top)] and in [k, top]
        lo = np.zeros_like(L) if part == 0 else np.minimum(k, top); hi = np.minimum(k, top) if part == 0 else top
        ok = hi > lo*(1+1e-14)
        if not ok.any(): continue
        Lk, lo, hi, wk = L[ok], lo[ok], hi[ok], wL[ok]
        x5, w5 = panels(np.linspace(0, 1, 8))
        LL = np.repeat(Lk[:, None], len(x5), 1); d = lo[:, None]+(hi-lo)[:, None]*x5; wt = wk[:, None]*(hi-lo)[:, None]*w5
        V = V1(LL, d, H)
        if part:
            d2 = d-(np.pi-2*LL); V = V+V1(np.pi-LL, d2, H)-np.pi/8*(1+np.exp(-4*H*(LL+d)))*d*d*d2*d2
        g = wt*f(rho*V)*4*np.pi*np.sin(LL)**2*np.exp(-4*H*(LL+d))
        for i, p in enumerate(phis): tot[i] += (g*p(LL+d)).sum()
    return rho**1.5*tot

H = .5; good = True
if not control:
    for L0 in (.7, 1.5):
        s = L0*(1+xg)/2; lead = np.pi*(wg*L0/2*np.sin(s)*np.sin(L0-s)/np.sin(L0)*np.exp(-4*H*s)).sum()
        q = [float(V1(np.array([L0]), np.array([d]), H)[0]/d**2/lead) for d in (.1, .01, .001)]
        print('(A) L = %.1f, quotient for d = 0.1, 0.01, 0.001: %.4f %.4f %.4f' % (L0, *q)); good &= abs(q[2]-1) < 1e-3
far = lambda t: bump(t, 1.9, 2.4)*(1-bump(t, .9, 1.4)); al = lambda t: bump(t, 1.9, 2.4)
ball = lambda h: np.where(h < np.pi/2, np.pi*(h*h+(np.cos(2*h)-1)/2), np.pi*(np.pi**2/4-1)+np.pi**2*(h-np.pi/2))*(h > 0)  # int_0^h Vol_3 of a ball in RP^3
k = 4/np.sqrt(6); lim = np.array([0, -3*(1+H*H), 3*ball(1.2)+4*np.pi*np.sin(1.2)**2, 3*ball(2.2)]); out = []
for r in (1e4, 1e5, 1e6):
    a = k*(E(r, H, (far, al), 2.45)-np.sqrt(r)*np.array([0, 1])); o = []
    for tq in (1.2, 2.2):
        ex = tq-np.pi/2-np.array([-.02, 0, .001, .003, .006, .01, .02, .05]) if tq > 1.6 else ()
        o.append(-k*(E(r, 0., (lambda t: ball(tq-t),), tq, ex)[0]-np.sqrt(r)*ball(tq)))
    out.append(np.array([*a, *o]))
    print('rho %.0e (B) far %.4f (limit 0), phi = 1 near x %.4f (limit %.4f) (C) tq = 1.2: %.3f (limit %.3f), tq = 2.2: %.3f (limit %.3f)'
          % (r, a[0], a[1], lim[1], o[0], lim[2], o[1], lim[3]))
if control:
    q = [out[i+1][0]/out[i][0] for i in (0, 1)]; good = all(abs(x-10**.5) < .1 for x in q)
    print('ratios of the far part for a factor 10 in rho: %.3f %.3f (sqrt 10 = 3.162)' % tuple(q))
    print('RESULT expanding control: far part grows like rho^(1/2), as it must' if good else 'RESULT expanding control FAILED')
else:
    err = [np.abs(a-lim) for a in out]; good &= all((err[i+1] < err[i]/2).all() for i in (0, 1))
    print('RESULT expanding: leading coefficient confirmed, all four errors shrink by more than 2 for each factor 10 in rho' if good else 'RESULT expanding FAILED')
sys.exit(0 if good else 1)
