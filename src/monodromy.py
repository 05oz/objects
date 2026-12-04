#!/usr/bin/env python3
"""
Walk a loop, come back exchanged.

The Alpoge Keller map F : C^3 -> C^3 is generically 3:1.  Downstairs, in the
invariants (p, q) = (1 + F2 F3, F1 F3^2), the three preimages of a point are
told apart by u = 1 + xy, a root of

    Delta1 u^3 + ((p-1)^2 - 12 q) u - 4 q = 0          (05oz/certify, cover_verify.py)

This film follows the three roots while the point (p, q) walks loops in the
complex line through the two distinguished points of the map: the collision
point (1, 0) and the hole (7/3, 4/27).  Layout: the u-plane, with time running
back to the left; nothing is placed by hand except the camera and the route.

numpy only.  Text via ImageMagick, video via ffmpeg.
  python3 src/monodromy.py --preview     quarter-size, fast
  python3 src/monodromy.py               1920x1080, 30 fps
  python3 src/monodromy.py --still       only the still
"""
import sys, os, math, cmath, shutil, subprocess, itertools, functools, time
import numpy as np

PREVIEW = '--preview' in sys.argv
STILL_ONLY = '--still' in sys.argv
SC = 0.5 if PREVIEW else 1.0
W, H = int(1920 * SC), int(1080 * SC)
FPS = 15 if PREVIEW else 30
SS = 2                    # supersampling of the braid layer (code assumes 2)
FS = 480                  # path samples per second of film
OUT = 'pieces'
os.makedirs(OUT, exist_ok=True)

LOGLINES = []
def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOGLINES.append(s)

# ----------------------------------------------------------------------------
# the object (transcribed from core_verify.py / cover_verify.py at 00f50dd; Delta2 as note sec. 5.3 prints it)
# ----------------------------------------------------------------------------
def Fmap(x, y, z):
    F1 = (1 + x*y)**3 * z + y**2 * (1 + x*y) * (4 + 3*x*y)
    F2 = y + 3*x*(1 + x*y)**2 * z + 3*x*y**2 * (4 + 3*x*y)
    F3 = 2*x - 3*x**2*y - x**3*z
    return F1, F2, F3

def ABC(u, s):
    A = u**3*s + u*(u - 1)**2*(3*u + 1)
    B = 3*u**2*s + 9*u**3 - 15*u**2 + 4*u + 2
    C = 5 - 3*u - s
    return A, B, C

def D1(p, q): return p**3 - 4*p**2 - 18*p*q + 5*p + 27*q**2 + 34*q - 2
def D2(p, q): return p**3 - 3*p**2 - 18*p*q + 3*p + 54*q**2 + 18*q - 1
def cubic(p, q): return D1(p, q), (p - 1)**2 - 12*q, -4*q

# lines through the collision point (1,0):  p = 1 + w,  q = lam * w
L0 = 1.0 / 9.0            # the line through the collision and the hole
L1 = 1.0 / 5.0            # the tilted line
WB = complex(2.0 / 3.0)   # base point: midway between collision (w=0) and hole (w=4/3)
HOLE = complex(4.0 / 3.0)
RHO = 0.19                # radius of the small circles on the tilted line

def branch_points(lam):
    f = 1 + 18*lam - 27*lam*lam
    rt = cmath.sqrt(complex(f*f - 64*lam))
    return (f + rt) / 2, (f - rt) / 2, complex(18*lam - 54*lam*lam)

PERMS = list(itertools.permutations(range(3)))

def track(lams, ws, r0):
    """Follow the three roots continuously along the path (lams[i], ws[i])."""
    n = len(ws)
    out = np.empty((n, 3), complex)
    prev = np.array(r0, complex)
    pl = None; pw = None
    for i in range(n):
        l = lams[i]; w = ws[i]
        if l != pl or w != pw:
            a, b, c = cubic(1 + w, l * w)
            r = np.roots(np.array([a, 0, b, c], complex))
            best = PERMS[0]; bc = 1e99
            for pm in PERMS:
                cst = abs(r[pm[0]] - prev[0]) + abs(r[pm[1]] - prev[1]) + abs(r[pm[2]] - prev[2])
                if cst < bc:
                    bc = cst; best = pm
            prev = r[list(best)]
            pl = l; pw = w
        out[i] = prev
    return out

def circ(c):
    return lambda s: c + (WB - c) * cmath.exp(2j * math.pi * s)

def lasso(c, rho):
    d = (c - WB) / abs(c - WB)
    Lg = abs(c - WB) - rho
    tot = 2 * Lg + 2 * math.pi * rho
    def f(s):
        sg = s * tot
        if sg < Lg:
            return WB + sg * d
        if sg < Lg + 2 * math.pi * rho:
            return c - rho * d * cmath.exp(1j * (sg - Lg) / rho)
        return WB + (tot - sg) * d
    return f

def ease(s):
    return s - 0.7 * math.sin(2 * math.pi * s) / (2 * math.pi)

def loop_perm(lam, fun, rbase, n=2400):
    ws = np.array([fun(k / n) for k in range(1, n + 1)], complex)
    r = track(np.full(n, lam), ws, rbase)
    end = r[-1]
    return np.array([int(np.argmin(np.abs(end[i] - rbase))) for i in range(3)])

def classify(before, after):
    same = int(np.sum(np.asarray(before) == np.asarray(after)))
    return {3: 'id', 1: 'swap', 0: 'cyc'}.get(same, '?')

# ----------------------------------------------------------------------------
# numeric checks (printed; a FAIL does not stop the render, it is shown loudly)
# ----------------------------------------------------------------------------
def checks():
    rng = np.random.default_rng(7)
    ok = lambda b: 'PASS' if b else 'FAIL'
    v = [Fmap(1, -1.5, 6.5), Fmap(-1, 1.5, 6.5), Fmap(0, 0, -0.25)]
    e = max(abs(a - b) for t in v for a, b in zip(t, (-0.25, 0, 0)))
    say(ok(e < 1e-12), 'triple collision F(1,-3/2,13/2)=F(-1,3/2,13/2)=F(0,0,-1/4)=(-1/4,0,0); max err', e)
    x, y, z = (rng.normal(size=40) + 1j * rng.normal(size=40) for _ in range(3))
    F1, F2, F3 = Fmap(x, y, z)
    p = 1 + F2 * F3; q = F1 * F3**2; u = 1 + x * y
    a, b, c = cubic(p, q)
    res = np.max(np.abs(a*u**3 + b*u + c) / (np.abs(a*u**3) + np.abs(b*u) + np.abs(c)))
    say(ok(res < 1e-8), 'u = 1+xy satisfies the cubic over (p,q) = (1+F2F3, F1F3^2) at 40 random complex points; rel. residual', res)
    w = rng.normal(size=40) + 1j * rng.normal(size=40)
    e1 = np.max(np.abs(D1(1 + w, w / 9) - w * (w - 4/3)**2))
    e2 = np.max(np.abs(D2(1 + w, w / 9) - w**2 * (w - 4/3)))
    say(ok(e1 < 1e-9 and e2 < 1e-9), 'on the line q=(p-1)/9:  Delta1 = w(w-4/3)^2,  Delta2 = w^2(w-4/3)   [w = p-1]; errs', e1, e2)
    ph, qh = 7/3, 4/27
    g = (3*ph*ph - 8*ph - 18*qh + 5, -18*ph + 54*qh + 34)
    say(ok(abs(g[0]) + abs(g[1]) < 1e-12), 'the hole (7/3,4/27) is a singular point of Delta1 = 0; gradient', g)
    ca, cb, c2 = branch_points(L1)
    e3 = np.max(np.abs(D1(1 + w, L1 * w) - w * (w - ca) * (w - cb)))
    e4 = np.max(np.abs(D2(1 + w, L1 * w) - w**2 * (w - c2)))
    say(ok(e3 < 1e-9 and e4 < 1e-9 and abs(ca - (1.76 + 0.32j)) < 1e-9 and abs(c2 - 1.44) < 1e-12),
        'on the tilted line q=(p-1)/5:  Delta1 = w(w-a)(w-b),  Delta2 = w^2(w-c)  with a, b = 1.76+-0.32i, c = 1.44; errs', e3, e4, '; got', ca, cb, c2)
    # the Delta2 point of the tilted line: one u, two different s (the erratum)
    pp, qq = 1 + c2, L1 * c2
    a, b, c = cubic(pp, qq)
    r = np.roots(np.array([a, 0, b, c], complex))
    d = [(abs(r[i] - r[j]), i, j) for i, j in ((0, 1), (0, 2), (1, 2))]
    d.sort()
    u0 = (r[d[0][1]] + r[d[0][2]]) / 2
    b0 = 9*u0**3 - 15*u0**2 + 4*u0 + 2; c0 = 5 - 3*u0
    ss = np.roots(np.array([-3*u0**2, 3*u0**2*c0 - b0, b0*c0 - (pp - 1)], complex))
    rs = [abs(ABC(u0, s)[0] * ABC(u0, s)[2]**2 - qq) for s in ss]
    say(ok(d[0][0] < 1e-5 and max(rs) < 1e-6 and abs(ss[0] - ss[1]) > 0.1),
        'over the Delta2 point: double root u =', np.round(u0, 6), ' carried by two different s =', np.round(ss, 5),
        ' (both satisfy G = (p,q); residuals', rs, ') -> three distinct preimages, as in the v0.1.2 erratum')

# ----------------------------------------------------------------------------
# plan the walk
# ----------------------------------------------------------------------------
checks()
r0 = np.roots(np.array(list(cubic(1 + WB, L0 * WB)), complex)[[0, 0, 1, 2]] * np.array([1, 0, 1, 1]))
r0 = np.array(sorted(r0, key=lambda v: (-round(v.real, 9), -v.imag)), complex)
say('base fibre at w = 2/3 on the special line: u =', np.round(r0, 6), '  sum =', abs(r0.sum()))

r1 = track(np.linspace(L0, L1, 600), np.full(600, WB), r0)[-1]
C1A, C1B, C2 = branch_points(L1)
CP_, CM_ = (C1A, C1B) if C1A.imag > 0 else (C1B, C1A)
PATH = {'hole': circ(HOLE), 'coll': circ(0j),
        'app': lasso(C2, RHO), 'escp': lasso(CP_, RHO), 'escm': lasso(CM_, RHO)}
PLAM = {'hole': L0, 'coll': L0, 'app': L1, 'escp': L1, 'escm': L1}
LP = {k: loop_perm(PLAM[k], PATH[k], r0 if PLAM[k] == L0 else r1) for k in PATH}
ID = np.arange(3)
CLS = {k: classify(ID, LP[k]) for k in LP}
EXPECT = {'hole': 'cyc', 'coll': 'swap', 'app': 'id', 'escp': 'swap', 'escm': 'swap'}
WORDS = {'id': 'unchanged', 'swap': 'two exchanged', 'cyc': 'all three cycled', '?': '?'}
for k in ('coll', 'hole', 'app', 'escp', 'escm'):
    say('PASS' if CLS[k] == EXPECT[k] else 'FAIL (expected %s)' % WORDS[EXPECT[k]],
        'loop %-5s: permutation of the base fibre %s -> %s' % (k, LP[k].tolist(), WORDS[CLS[k]]))

st = ID.copy()
for k in ('hole', 'hole', 'coll', 'hole'):
    st = LP[k][st]
target = LP['hole'][st]
chosen = None
for od in (('app', 'escm', 'escp'), ('app', 'escp', 'escm')):
    q_ = st.copy()
    for k in od:
        q_ = LP[k][q_]
    if (q_ == target).all():
        chosen = od; break
if chosen is None:
    chosen = ('app', 'escm', 'escp')
    say('FAIL the three small loops do not compose to the loop around the hole in either order; closing adaptively')
else:
    say('PASS the three small loops on the tilted line, in order', chosen, ', compose to the one loop around the hole')
for k in chosen:
    st = LP[k][st]
closing = None
for n_ in range(0, 5):
    for word in itertools.product(('coll', 'hole'), repeat=n_):
        q_ = st.copy()
        for k in word:
            q_ = LP[k][q_]
        if (q_ == ID).all():
            closing = word; break
    if closing is not None:
        break
if closing is None:
    closing = ()
    say('FAIL could not find a closing word; the film will not loop seamlessly')
PROGRAM = ['hole', 'hole', 'coll', 'hole', 'tilt'] + list(chosen) + ['untilt'] + list(closing)
say('walk:', ' '.join(PROGRAM))

DUR_C, DUR_L, HOLD, DUR_T, HOLD_T = 4.2, 4.6, 0.8, 2.4, 0.3
SEGS = []; lam_l = []; w_l = []
for nm in PROGRAM:
    i0 = len(w_l)
    if nm in ('tilt', 'untilt'):
        nmv = int(round(DUR_T * FS)); n = nmv + int(round(HOLD_T * FS))
        for i in range(n):
            s = ease(min(i / nmv, 1.0))
            if nm == 'untilt':
                s = 1 - s
            lam_l.append(L0 + (L1 - L0) * s); w_l.append(WB)
        SEGS.append(dict(name=nm, i0=i0, n=n, nm=nmv, loop=False))
    else:
        dur = DUR_L if nm in ('app', 'escp', 'escm') else DUR_C
        nmv = int(round(dur * FS)); n = nmv + int(round(HOLD * FS))
        f = PATH[nm]
        for i in range(n):
            s = ease(min(i / nmv, 1.0))
            w_l.append(WB if i >= nmv else f(s)); lam_l.append(PLAM[nm])
        SEGS.append(dict(name=nm, i0=i0, n=n, nm=nmv, loop=True))
LAM = np.array(lam_l, float); WW = np.array(w_l, complex)
N = len(WW); T_TOTAL = N / FS
STARTS = np.array([s['i0'] for s in SEGS])
t0 = time.time()
U = track(LAM, WW, r0)                       # the three strands
HOME = track(LAM, np.full(N, WB), r0)        # the three starting places (the base fibre)
say('tracked %d path samples in %.1f s; film length %.1f s' % (N, time.time() - t0, T_TOTAL))
say('PASS' if np.max(np.abs(U.sum(axis=1))) < 1e-8 else 'FAIL',
    'trace identity along the whole walk: max |u1+u2+u3| =', np.max(np.abs(U.sum(axis=1))))
sep = np.min([np.min(np.abs(U[:, i] - U[:, j])) for i, j in ((0, 1), (0, 2), (1, 2))])
stp = np.max(np.abs(np.diff(U, axis=0)))
say('PASS' if stp < 0.25 * sep else 'FAIL', 'tracking margin: min strand separation %.4f, max step %.5f' % (sep, stp))
say('PASS' if np.max(np.abs(U[-1] - U[0])) < 1e-6 else 'FAIL',
    'the walk closes: every strand is back on its own starting place; err', np.max(np.abs(U[-1] - U[0])))

prev_state = ID.copy(); seen = {tuple(ID.tolist())}
for sg in SEGS:
    if sg['loop']:
        i = sg['i0'] + sg['nm']
        stt = np.array([int(np.argmin(np.abs(U[i, c] - HOME[i]))) for c in range(3)])
        sg['state'] = stt; sg['res'] = classify(prev_state, stt)
        seen.add(tuple(stt.tolist())); prev_state = stt
        say('  after loop %-5s: colours stand on places %s  (%s)' % (sg['name'], stt.tolist(), WORDS[sg['res']]))
say('PASS' if len(seen) == 6 else 'FAIL', 'orderings visited during the film: %d of 6' % len(seen))
with open(os.path.join(OUT, 'monodromy-checks.txt'), 'w') as fh:
    fh.write('\n'.join(LOGLINES) + '\n')

# ----------------------------------------------------------------------------
# camera
# ----------------------------------------------------------------------------
TH, PS = math.radians(60), math.radians(17)
CT, ST, CP, SP = math.cos(TH), math.sin(TH), math.cos(PS), math.sin(PS)
X0, Y0, LT = 1530 * SC, 600 * SC, 1200 * SC
UMI = float(np.max(np.abs(U.imag))); UMR = float(np.max(np.abs(U.real)))
S = min(140 * SC, 0.38 * H / (UMI * CP + UMR * ST * SP + 1e-9), (W - X0 - 40 * SC) / (UMR * CT + 1e-9))
T_HIST = 9.0

def proj(u, age, kap):
    u = np.asarray(u, complex)
    a = u.real; b = u.imag; h = kap * np.asarray(age, float)
    xr = a * CT - h * ST
    zr = a * ST + h * CT
    yr = b * CP + zr * SP
    return X0 + S * xr, Y0 - S * yr, b * SP - zr * CP      # screen x, screen y, nearness

COL = np.array([[1.00, 0.72, 0.22], [0.22, 0.80, 0.92], [0.96, 0.32, 0.58]], np.float32)
WHITE = np.array([1, 1, 1], np.float32)
GREY = np.array([0.60, 0.63, 0.70], np.float32)
RAILC = (0.55 * COL + 0.10).astype(np.float32)

# ----------------------------------------------------------------------------
# z-buffered sphere stamps for the tubes
# ----------------------------------------------------------------------------
def make_stamp(Ri, rgb, flat=False):
    g = np.arange(-Ri, Ri + 1, dtype=np.float32)
    dx, dy = np.meshgrid(g, g)
    r2 = dx * dx + dy * dy
    ins = r2 <= Ri * Ri
    zo = np.sqrt(np.maximum(Ri * Ri - r2, 0))
    DZ = np.where(ins, zo / (S * SS), -np.inf).astype(np.float32)
    nx, ny, nz = dx / Ri, -dy / Ri, zo / Ri
    if flat:
        col = np.ones(dx.shape + (1,), np.float32) * rgb
    else:
        l = np.array([-0.35, 0.55, 0.76]); l = l / np.linalg.norm(l)
        hv = l + np.array([0, 0, 1.0]); hv = hv / np.linalg.norm(hv)
        lamb = np.clip(nx * l[0] + ny * l[1] + nz * l[2], 0, 1)
        spec = np.clip(nx * hv[0] + ny * hv[1] + nz * hv[2], 0, 1) ** 30
        edge = np.clip(nz * 2.2, 0, 1) ** 0.7
        col = (rgb * (0.24 + 0.76 * lamb)[..., None] + 0.30 * spec[..., None]) * edge[..., None]
    rgba = np.concatenate([col, np.ones(dx.shape + (1,))], axis=2).astype(np.float32)
    return Ri, DZ, rgba

RT = 6.5 * SC
R_TUBE = max(2, int(round(RT * SS)))
R_HEAD = max(3, int(round(11 * SC * SS)))
R_RAIL = max(2, int(round(1.6 * SC * SS)))
R_SPINE = max(2, int(round(2.2 * SC * SS)))
STAMPS = [make_stamp(R_TUBE, COL[k]) for k in range(3)] + \
         [make_stamp(R_HEAD, np.minimum(COL[k] * 1.1, 1)) for k in range(3)] + \
         [make_stamp(R_RAIL, RAILC[k], flat=True) for k in range(3)] + \
         [make_stamp(R_SPINE, np.array([0.92, 0.94, 1.0], np.float32), flat=True)]
PAD = R_HEAD + 2
W2, H2 = W * SS, H * SS
ZB = np.full((H2 + 2 * PAD, W2 + 2 * PAD), -np.inf, np.float32)
RG = np.zeros((H2 + 2 * PAD, W2 + 2 * PAD, 4), np.float32)
STEP = 0.45 * RT
DR, DSP = 0.10, 0.03

def braid(frame, t, T_hist):
    kap = LT / (S * ST * T_hist)
    M = int(T_hist * FS)
    i_now = int(round(t * FS))
    ar = np.arange(M)
    ages = ar / FS
    idx = (i_now - ar) % N
    fall = np.clip((T_hist - ages) / (0.3 * T_hist), 0, 1) ** 1.5
    LX, LY, LN, LF, LK = [], [], [], [], []
    for k in range(3):
        sx, sy, nr = proj(U[idx, k], ages, kap)
        cum = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(sx), np.diff(sy)))])
        sel = np.minimum(np.searchsorted(cum, np.arange(0.0, cum[-1], STEP)), M - 1)
        LX.append(sx[sel]); LY.append(sy[sel]); LN.append(nr[sel]); LF.append(fall[sel])
        LK.append(np.full(len(sel), k))
        LX.append(sx[:1]); LY.append(sy[:1]); LN.append(nr[:1]); LF.append(np.ones(1)); LK.append(np.full(1, 3 + k))
    ra = (t % DR) + DR * np.arange(int(T_hist / DR) + 1); ra = ra[ra < T_hist]
    ri = np.rint((t - ra) * FS).astype(np.int64) % N
    rf = np.clip((T_hist - ra) / (0.3 * T_hist), 0, 1) ** 1.5
    for k in range(3):
        sx, sy, nr = proj(HOME[ri, k], ra, kap)
        LX.append(sx); LY.append(sy); LN.append(nr); LF.append(rf); LK.append(np.full(len(ra), 6 + k))
    sa = (t % DSP) + DSP * np.arange(int(T_hist / DSP) + 1); sa = sa[sa < T_hist]
    si = np.rint((t - sa) * FS).astype(np.int64) % N
    sx, sy, nr = proj(U[si].sum(axis=1), sa, kap)        # the spine: the sum of the three strands
    LX.append(sx); LY.append(sy); LN.append(nr)
    LF.append(np.clip((T_hist - sa) / (0.3 * T_hist), 0, 1) ** 1.5); LK.append(np.full(len(sa), 9))
    ax = np.rint(np.concatenate(LX) * SS).astype(np.int64)
    ay = np.rint(np.concatenate(LY) * SS).astype(np.int64)
    an = np.concatenate(LN).astype(np.float32)
    af = np.concatenate(LF).astype(np.float32)
    ak = np.concatenate(LK).astype(np.int64)
    ok = (ax >= 0) & (ax < W2) & (ay >= 0) & (ay < H2) & (af > 0.02)
    ax, ay, an, af, ak = ax[ok], ay[ok], an[ok], af[ok], ak[ok]
    if len(ax) == 0:
        return
    bx0 = max(0, int((ax.min() - PAD) // SS * SS)); bx1 = min(W2, int(((ax.max() + PAD) // SS + 1) * SS))
    by0 = max(0, int((ay.min() - PAD) // SS * SS)); by1 = min(H2, int(((ay.max() + PAD) // SS + 1) * SS))
    for x, y, n_, f, k in zip(ax.tolist(), ay.tolist(), an.tolist(), af.tolist(), ak.tolist()):
        Ri, DZ, RGBA = STAMPS[k]
        ya = y + PAD - Ri; yb = y + PAD + Ri + 1; xa = x + PAD - Ri; xb = x + PAD + Ri + 1
        zw = ZB[ya:yb, xa:xb]
        d = DZ + np.float32(n_)
        m = d > zw
        zw[m] = d[m]
        if f >= 0.999:
            RG[ya:yb, xa:xb][m] = RGBA[m]
        else:
            RG[ya:yb, xa:xb][m] = RGBA[m] * np.float32(f)
    sub = RG[PAD + by0:PAD + by1, PAD + bx0:PAD + bx1]
    ds = (sub[0::2, 0::2] + sub[1::2, 0::2] + sub[0::2, 1::2] + sub[1::2, 1::2]) * np.float32(0.25)
    fr = frame[by0 // 2:by1 // 2, bx0 // 2:bx1 // 2]
    fr *= (1 - ds[..., 3:4])
    fr += ds[..., :3]
    ZB[by0:by1 + 2 * PAD, bx0:bx1 + 2 * PAD] = -np.inf
    RG[by0:by1 + 2 * PAD, bx0:bx1 + 2 * PAD] = 0

# ----------------------------------------------------------------------------
# 2D helpers
# ----------------------------------------------------------------------------
def add_pts(img, xs, ys, rgb, wgt):
    xs = np.asarray(xs, float); ys = np.asarray(ys, float)
    x0 = np.floor(xs).astype(np.int64); y0 = np.floor(ys).astype(np.int64)
    fx = xs - x0; fy = ys - y0
    rgb = np.asarray(rgb, np.float32)
    for dx, dy, wt in ((0, 0, (1 - fx) * (1 - fy)), (1, 0, fx * (1 - fy)), (0, 1, (1 - fx) * fy), (1, 1, fx * fy)):
        xi = x0 + dx; yi = y0 + dy
        ok = (xi >= 0) & (xi < img.shape[1]) & (yi >= 0) & (yi < img.shape[0])
        vals = ((wt[ok] * wgt)[:, None] * rgb[None, :]).astype(np.float32)
        np.add.at(img, (yi[ok], xi[ok]), vals)

def polyline(img, xs, ys, rgb, a, closed=False):
    xs = np.atleast_1d(np.asarray(xs, float)); ys = np.atleast_1d(np.asarray(ys, float))
    if closed:
        xs = np.append(xs, xs[0]); ys = np.append(ys, ys[0])
    if len(xs) < 2:
        return
    cum = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xs), np.diff(ys)))])
    if cum[-1] <= 0:
        return
    tt = np.linspace(0, cum[-1], int(cum[-1] / 0.6) + 2)
    add_pts(img, np.interp(tt, cum, xs), np.interp(tt, cum, ys), rgb, a * 0.6)

def disc(img, x, y, r, rgb, a=1.0, ring=0.0):
    x = float(x); y = float(y); r = float(r)
    x0 = max(int(x - r - 2), 0); x1 = min(int(x + r + 3), img.shape[1])
    y0 = max(int(y - r - 2), 0); y1 = min(int(y + r + 3), img.shape[0])
    if x1 <= x0 or y1 <= y0:
        return
    yy, xx = np.mgrid[y0:y1, x0:x1]
    d = np.hypot(xx - x, yy - y)
    cov = np.clip(r + 0.5 - d, 0, 1)
    if ring > 0:
        cov = cov * np.clip(d - (r - ring) + 0.5, 0, 1)
    cov = (cov * a)[..., None].astype(np.float32)
    img[y0:y1, x0:x1] = img[y0:y1, x0:x1] * (1 - cov) + np.asarray(rgb, np.float32) * cov

# ----------------------------------------------------------------------------
# text (ImageMagick -> PGM on stdout); the film is still made if this fails
# ----------------------------------------------------------------------------
IM = shutil.which('magick') or shutil.which('convert')
FONT = os.environ.get('MONODROMY_FONT')
TEXT_OK = [IM is not None]

def parse_pgm(data):
    if data[:2] != b'P5':
        return None
    pos = 2; vals = []
    while len(vals) < 3:
        while pos < len(data) and data[pos:pos + 1].isspace():
            pos += 1
        if data[pos:pos + 1] == b'#':
            while pos < len(data) and data[pos:pos + 1] != b'\n':
                pos += 1
            continue
        s0 = pos
        while data[pos:pos + 1].isdigit():
            pos += 1
        if pos == s0:
            return None
        vals.append(int(data[s0:pos]))
    pos += 1
    w, h, mx = vals
    if mx != 255 or len(data) - pos < w * h:
        return None
    return np.frombuffer(data, np.uint8, w * h, pos).reshape(h, w).astype(np.float32) / 255.0

@functools.lru_cache(maxsize=None)
def TX(s, px):
    if not TEXT_OK[0]:
        return None
    try:
        cmd = [IM, '-background', 'black', '-fill', 'white']
        if FONT:
            cmd += ['-font', FONT]
        cmd += ['-pointsize', str(max(6, int(px))), 'label:' + s, '-colorspace', 'Gray', '-depth', '8', 'pgm:-']
        r = subprocess.run(cmd, capture_output=True, timeout=60)
        m = parse_pgm(r.stdout)
    except Exception:
        m = None
    if m is None:
        TEXT_OK[0] = False
        print('NOTE: ImageMagick text rendering failed; the film is rendered without text.', flush=True)
    return m

def blit(frame, s, px, x, y, rgb, a=1.0, anchor='l'):
    if a <= 0.01:
        return
    m = TX(s, int(round(px * SC)))
    if m is None:
        return
    h, w = m.shape
    x = int(x - (w if anchor == 'r' else w / 2 if anchor == 'c' else 0)); y = int(y)
    x0 = max(x, 0); y0 = max(y, 0); x1 = min(x + w, W); y1 = min(y + h, H)
    if x1 <= x0 or y1 <= y0:
        return
    mm = (m[y0 - y:y1 - y, x0 - x:x1 - x] * a)[..., None]
    frame[y0:y1, x0:x1] = frame[y0:y1, x0:x1] * (1 - mm) + np.asarray(rgb, np.float32) * mm

# ----------------------------------------------------------------------------
# static background
# ----------------------------------------------------------------------------
yy = np.linspace(0, 1, H, dtype=np.float32)[:, None, None]
BG = (np.array([0.030, 0.034, 0.050], np.float32) + yy * np.array([0.012, 0.012, 0.016], np.float32)) \
     * np.ones((H, W, 3), np.float32)
DIM = np.array([0.62, 0.65, 0.72], np.float32)
blit(BG, 'Walk a loop, come back exchanged', 34, 40 * SC, 34 * SC, WHITE)
blit(BG, 'three preimages under the Alpöge Keller map, drawn by u = 1 + xy, while the (p, q) of their image walks loops', 20, 40 * SC, 82 * SC, DIM)
blit(BG, 'white spine: their sum, always 0.   dotted rails: the three starting places.', 20, 40 * SC, 110 * SC, DIM)
blit(BG, 'Map: L. Alpöge, 2026.  S3 monodromy: MathOverflow 513387, A. Lou.  '
         'The hole: ulam.ai; independently Mayner, Shaska.',
     15, W - 30 * SC, H - 52 * SC, DIM * 0.8, 1.0, 'r')
blit(BG, 'Trace identity: Mayner (in x), Shaska (in s).  '
         'The cubic written in u: Half Ounce Research, 05oz/certify 00f50dd.',
     15, W - 30 * SC, H - 30 * SC, DIM * 0.8, 1.0, 'r')

NAME = {'hole': 'a loop around the hole', 'coll': 'a loop around the collision',
        'tilt': "tilting the line about the collision: the hole's point splits in three",
        'untilt': 'tilting back: the three points fuse at the hole',
        'app': 'a loop around the apparent branch point (Delta2 = 0)',
        'escp': 'a loop around an escape point (Delta1 = 0)',
        'escm': 'a loop around the other escape point (Delta1 = 0)'}
SHORT = {'hole': 'around the hole', 'coll': 'around the collision', 'app': 'around the apparent branch point',
         'escp': 'around an escape point', 'escm': 'around an escape point'}
RES = {'id': 'returned unchanged', 'swap': 'returned with two exchanged', 'cyc': 'returned with all three cycled', '?': '?'}

def seg_at(i):
    return int(np.searchsorted(STARTS, i, side='right') - 1)

def last_done(i):
    si = seg_at(i); sg = SEGS[si]
    if sg['loop'] and i - sg['i0'] >= sg['nm']:
        return sg
    j = si - 1
    while not SEGS[j % len(SEGS)]['loop']:
        j -= 1
    return SEGS[j % len(SEGS)]

def captions(frame, i):
    sg = SEGS[seg_at(i)]
    blit(frame, NAME[sg['name']], 28, W - 40 * SC, 36 * SC, WHITE, 1.0, 'r')
    pv = last_done(i)
    blit(frame, 'last completed loop, ' + SHORT[pv['name']] + ': ' + RES[pv['res']], 20, W - 40 * SC, 80 * SC, DIM, 1.0, 'r')
    stt = pv['state']
    for j in range(3):
        x = W - 56 * SC - (2 - j) * 46 * SC; y = 134 * SC
        disc(frame, x, y, 16 * SC, RAILC[j], 1.0, ring=2.2 * SC)
        occ = [c for c in range(3) if stt[c] == j]
        if occ:
            disc(frame, x, y, 10 * SC, COL[occ[0]], 1.0)
    blit(frame, 'standing on the three starting places:', 18, W - 56 * SC - 3 * 46 * SC, 123 * SC, DIM, 1.0, 'r')

# ----------------------------------------------------------------------------
# the current u-plane, and the inset map of the line
# ----------------------------------------------------------------------------
def plane_deco(frame, heads, home):
    th = np.linspace(0, 2 * math.pi, 181)
    for rad, a in ((1, 0.11), (2, 0.08), (3, 0.06), (4, 0.05)):
        if rad <= max(UMI, UMR) + 0.4:
            sx, sy, _ = proj(rad * np.exp(1j * th), 0.0, 1.0)
            polyline(frame, sx, sy, WHITE, a)
    R = min(4.0, math.ceil(max(UMI, UMR)))
    for ax_ in (np.array([-R, R], complex), 1j * np.array([-R, R], complex)):
        sx, sy, _ = proj(ax_, 0.0, 1.0)
        polyline(frame, sx, sy, WHITE, 0.09)
    sx, sy, _ = proj(heads, 0.0, 1.0)
    polyline(frame, sx, sy, WHITE, 0.22, closed=True)
    hx, hy, _ = proj(home, 0.0, 1.0)
    for k in range(3):
        disc(frame, hx[k], hy[k], 13 * SC, RAILC[k], 0.9, ring=1.8 * SC)

IXC, IYC, IS = 330 * SC, 885 * SC, 150 * SC
PANEL = (int(50 * SC), int(745 * SC), int(625 * SC), int(1040 * SC))
WALK = np.array([1.0, 0.95, 0.6], np.float32)

def iw(w):
    w = np.asarray(w, complex)
    return IXC + IS * (w.real - 0.75), IYC - IS * w.imag

def inset(frame, i):
    x0, y0, x1, y1 = PANEL
    frame[y0:y1, x0:x1] *= 0.42
    lam = float(LAM[i]); tf = min(max((lam - L0) / (L1 - L0), 0.0), 1.0)
    ax_, ay_ = iw(np.array([-1.0, 2.55]))
    polyline(frame, ax_, ay_, WHITE, 0.10)
    sg = SEGS[seg_at(i)]
    if sg['loop']:
        a = sg['i0']; b = a + sg['nm']
        px, py = iw(WW[a:b + 1:4]); polyline(frame, px, py, WHITE, 0.22)
        j = min(i, b)
        if j > a + 8:
            px, py = iw(WW[a:j + 1:4]); polyline(frame, px, py, WALK, 0.55)
    bx, by = iw(WB); disc(frame, bx, by, 3 * SC, GREY, 1.0)
    c1a, c1b, c2 = branch_points(lam)
    for c in (0j, c2):
        x, y = iw(c); disc(frame, x, y, 10 * SC, WHITE, 0.9, ring=1.8 * SC)
    for c in (0j, c1a, c1b):
        x, y = iw(c); disc(frame, x, y, 4.5 * SC, WHITE, 1.0)
    x, y = iw(WW[i]); disc(frame, x, y, 10 * SC, WALK, 0.25); disc(frame, x, y, 5 * SC, WALK, 1.0)
    x, y = iw(0j); blit(frame, 'collision', 16, x, y + 14 * SC, DIM, 1.0, 'c')
    x, y = iw(HOLE); blit(frame, 'hole', 16, x, y + 14 * SC, DIM, 1.0 - tf, 'c')
    x, y = iw(c2); blit(frame, 'apparent', 15, x, y + 34 * SC, DIM, tf, 'c')
    up = c1a if c1a.imag >= c1b.imag else c1b
    x, y = iw(up); blit(frame, 'escape', 15, x, y - 54 * SC, DIM, tf, 'c')
    x, y = iw(up.conjugate()); blit(frame, 'escape', 15, x, y + 34 * SC, DIM, tf, 'c')
    blit(frame, 'the complex line through the collision and the hole', 16, x0 + 12 * SC, y0 + 8 * SC, DIM, 1.0 - tf)
    blit(frame, 'the same line, tilted about the collision', 16, x0 + 12 * SC, y0 + 8 * SC, DIM, tf)
    blit(frame, 'dot: on Delta1 = 0, where preimages leave to infinity', 14, x0 + 12 * SC, y1 - 46 * SC, DIM * 0.85)
    blit(frame, 'ring: on Delta2 = 0, where two preimages only share u', 14, x0 + 12 * SC, y1 - 25 * SC, DIM * 0.85)

def compose(t, T_hist):
    i_now = int(round(t * FS)) % N
    frame = BG.copy()
    plane_deco(frame, U[i_now], HOME[i_now])
    braid(frame, t, T_hist)
    inset(frame, i_now)
    captions(frame, i_now)
    return (np.clip(frame, 0, 1) * 255 + 0.5).astype(np.uint8)

# ----------------------------------------------------------------------------
# output
# ----------------------------------------------------------------------------
FFMPEG = shutil.which('ffmpeg')

def write_still(img, path):
    if FFMPEG:
        p = subprocess.Popen([FFMPEG, '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24',
                              '-s', '%dx%d' % (W, H), '-i', '-', '-frames:v', '1', path], stdin=subprocess.PIPE)
        p.stdin.write(img.tobytes()); p.stdin.close()
        if p.wait() != 0:
            print('ffmpeg failed: no still written.'); sys.exit(1)
    else:
        path = path[:-4] + '.ppm'
        with open(path, 'wb') as fh:
            fh.write(b'P6\n%d %d\n255\n' % (W, H)); fh.write(img.tobytes())
    print('wrote', path, flush=True)

# still: the hole's loop taken apart -- nothing, a swap, a swap -- in one braid
lassos = [s for s in SEGS if s['name'] in ('app', 'escp', 'escm')]
if lassos:
    t_p = (lassos[-1]['i0'] + lassos[-1]['nm']) / FS + 0.4
    span = t_p - lassos[0]['i0'] / FS + 0.3
else:
    t_p, span = T_TOTAL * 0.5, T_HIST
suffix = '-preview' if PREVIEW else ''
write_still(compose(t_p, span * 1.3), os.path.join(OUT, 'monodromy%s.png' % suffix))

if not STILL_ONLY:
    if not FFMPEG:
        print('ffmpeg not found: no film written.'); sys.exit(1)
    mp4 = os.path.join(OUT, 'monodromy%s.mp4' % suffix)
    p = subprocess.Popen([FFMPEG, '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24',
                          '-s', '%dx%d' % (W, H), '-r', str(FPS), '-i', '-', '-an', '-c:v', 'libx264',
                          '-preset', 'medium', '-crf', '17', '-pix_fmt', 'yuv420p', '-movflags', '+faststart', mp4],
                         stdin=subprocess.PIPE)
    NF = int(round(T_TOTAL * FPS))
    t0 = time.time()
    for f in range(NF):
        p.stdin.write(compose(f / FPS, T_HIST).tobytes())
        if f % 60 == 0:
            el = time.time() - t0
            print('frame %d / %d   %.0f s elapsed, about %.0f s left'
                  % (f, NF, el, el / (f + 1) * (NF - f - 1)), flush=True)
    p.stdin.close()
    if p.wait() != 0:
        print('ffmpeg failed: no film written.'); sys.exit(1)
    print('wrote', mp4, '(%.1f s, loops seamlessly)' % T_TOTAL, flush=True)
print('checks are in', os.path.join(OUT, 'monodromy-checks.txt'))
BAD = [s for s in LOGLINES if s.startswith('FAIL')]
if BAD or not TEXT_OK[0]:
    print('exit status 1: %d check(s) failed%s' % (len(BAD), '' if TEXT_OK[0] else '; the text could not be drawn'),
          flush=True)
    sys.exit(1)
