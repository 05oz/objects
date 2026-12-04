#!/usr/bin/env python3
"""Where two sheets seem to merge.

The minimal cubic of the 3:1 cover of the Alpoge Keller map,
    Delta1*u^3 + ((p-1)^2 - 12q)*u - 4q = 0,
drawn as a real surface: target invariants (p, q) horizontal, u = 1+xy vertical,
colour = the other source invariant s = x^2 z.  The surface is the image of the
real (u, s) plane under (u, s) -> (p, q, u), so every drawn point is a real
source point and its colour is exact.  With c = C = 5 - 3u - s:
    p = 1 + (4u+2) c - 3 u^2 c^2,     q = (u^2+u) c^2 - u^3 c^3.
numpy only.  Floating point; claims nothing beyond the note (characteristic 0).
"""
import os, sys, math, time, zlib, struct, argparse, subprocess, shutil
import numpy as np

# ---------------------------------------------------------------- window
P_MIN, P_MAX = -12.0, 4.0
Q_MIN, Q_MAX = -9.5, 6.5
U_MIN, U_MAX = -2.25, 2.25
PC, QC = 0.5 * (P_MIN + P_MAX), 0.5 * (Q_MIN + Q_MAX)
HP = 0.5 * (P_MAX - P_MIN)          # p and q share one scale
UH = 0.5 * (U_MAX - U_MIN)
HY = 0.70                            # box half-height in world units
FIT = 0.94 / math.sqrt(2.0)
AZ0, EL = math.pi - 0.5, math.radians(27.0)
LEVEL = 0.25                         # level lines u = k/4
S0 = 4.0                             # colour = (2/pi) atan(s / S0)
NU, NT, NCAP, BATCH = 720, 480, 500, 3_000_000
ZFAR = 1.7
F32, U32 = np.float32, np.uint32

BG = np.array([14, 15, 20], F32) / 255
OVC = np.array([[78, 82, 94], [255, 255, 255], [255, 205, 110], [150, 154, 168],
                [255, 255, 255], [10, 10, 14], [0, 0, 0], [0, 0, 0]], F32) / 255
OV_BOX, OV_CURVE, OV_LINE, OV_GHOST, OV_DOT, OV_RING = 0, 1, 2, 3, 4, 5
_cp = np.array([[-1.0, 18, 30, 80], [-0.6, 33, 102, 172], [-0.25, 103, 190, 200],
                [0.0, 240, 236, 220], [0.25, 250, 190, 90], [0.6, 214, 80, 60],
                [1.0, 110, 15, 70]])
_g = np.linspace(-1, 1, 4096)
LUT = np.stack([np.interp(_g, _cp[:, 0], _cp[:, k]) for k in (1, 2, 3)], 1).astype(F32) / 255


# ---------------------------------------------------------------- mathematics
def D1(p, q):
    return p**3 - 4*p**2 - 18*p*q + 5*p + 27*q**2 + 34*q - 2


def D2(p, q):
    return p**3 - 3*p**2 - 18*p*q + 3*p + 54*q**2 + 18*q - 1


def param(u, t, sg):
    """Point of the surface at height u.  t in [0,1] runs p from its highest
    value in the window down to P_MIN; sg = +-1 picks the root c of
    3u^2 c^2 - (4u+2) c + (p-1) = 0.  Returns p, q, c."""
    u = np.where(np.abs(u) < 1e-9, 1e-9, u)
    beta = 4*u + 2
    P0 = 1 + beta*beta / (12*u*u)                  # largest p on this level
    p_hi = np.minimum(P_MAX, P0)
    rlo = np.sqrt(np.maximum(P0 - P_MAX, 0.0))
    rhi = np.sqrt(P0 - P_MIN)
    lam = t * (p_hi - P_MIN) / (rhi + rlo)
    p = p_hi - lam * (lam + 2*rlo)
    D = math.sqrt(12.0) * np.abs(u) * (rlo + lam)
    den = beta - sg*D
    c = np.where(sg*beta >= 0, (beta + sg*D) / (6*u*u),
                 2*(p - 1) / np.where(den == 0, 1.0, den))
    q = c*c * (u*u + u - u**3 * c)
    return p, q, c


def dcurve(u):
    """Double curve: the point (p, q) that two different c share at height u."""
    w = 2*(2*u + 1)*(u - 1) / (3*u*u)
    return 1 + w, 2*(2*u + 1)*(u - 1)**2 / (27*u**3)


def need(ok):
    """A check that also holds under python3 -O: stop the run if it fails."""
    if not ok:
        sys.exit('sheets.py: the check at line %d failed; nothing drawn' % sys._getframe(1).f_lineno)


def checks():
    out = []
    rng = np.random.default_rng(1)
    u = rng.uniform(-2.2, 2.2, 4000); c = rng.uniform(-3, 3, 4000); s = 5 - 3*u - c
    A = u**3*s + u*(u - 1)**2*(3*u + 1)
    B = 3*u**2*s + 9*u**3 - 15*u**2 + 4*u + 2
    C = 5 - 3*u - s
    p, q = 1 + B*C, A*C**2
    p2 = 1 + (4*u + 2)*c - 3*u*u*c*c; q2 = (u*u + u)*c*c - u**3*c**3
    need(np.max(np.abs(p - p2) / (1 + np.abs(p))) < 1e-9)
    need(np.max(np.abs(q - q2) / (1 + np.abs(q))) < 1e-9)
    L = (p - 1)**2 - 12*q
    f = D1(p, q)*u**3 + L*u - 4*q
    sc = np.abs(D1(p, q)*u**3) + np.abs(L*u) + np.abs(4*q) + 1
    need(np.max(np.abs(f)/sc) < 1e-9)
    out.append("CHECK (u,s) -> (1+BC, AC^2, u) lies on Delta1 u^3 + ((p-1)^2-12q) u - 4q = 0")
    pc_ = 4*u + 2 - 6*u*u*c; qc_ = 2*(u*u + u)*c - 3*u**3*c*c
    pu_ = 4*c - 6*u*c*c; qu_ = (2*u + 1)*c*c - 3*u*u*c**3
    need(np.max(np.abs(pc_*qu_ - qc_*pu_ - 2*c*c) / (1 + np.abs(pc_*qu_))) < 1e-9)
    out.append("CHECK vertical component of the surface normal = 2C^2 = det JG")
    tt = rng.uniform(0, 1, 4000); sg = np.where(rng.uniform(size=4000) < 0.5, 1.0, -1.0)
    pp, qq, cc = param(u, tt, sg)
    ok = np.isfinite(qq) & (np.abs(cc) < 1e3)
    need(np.max(np.abs(pp - (1 + (4*u + 2)*cc - 3*u*u*cc*cc))[ok] / (1 + np.abs(pp[ok]))) < 1e-7)
    need(pp.min() > P_MIN - 1e-9 and pp.max() < P_MAX + 1e-9)
    # crossing: two different s, one (p,q,u), for u > -1/2
    u = np.concatenate([rng.uniform(-0.45, -0.05, 500), rng.uniform(0.05, 2.2, 500)])
    m = np.sqrt((2*u + 1)/3)
    ca, cb = m*(m + 1)/u**2, m*(m - 1)/u**2
    pq = lambda c: (1 + (4*u + 2)*c - 3*u*u*c*c, (u*u + u)*c*c - u**3*c**3)
    (pa, qa), (pb, qb) = pq(ca), pq(cb); pd, qd = dcurve(u)
    sc = 1 + np.abs(pa) + np.abs(qa)
    need(np.max((np.abs(pa - pb) + np.abs(qa - qb) + np.abs(pa - pd) + np.abs(qa - qd))/sc) < 1e-8)
    w = pd - 1
    need(np.max(np.abs(D2(pd, qd)) / (np.abs(w)**3 + 18*np.abs(w*qd) + 54*qd*qd + 1)) < 1e-8)
    need(np.min(np.abs(ca - cb)) > 0)
    out.append("CHECK over Delta2 = 0, u > -1/2: two real points, same (p,q,u), different s  (a crossing)")
    for uu, tgt in ((0.25, (-11, 4)), (-0.2, (-11, -8))):
        pd, qd = dcurve(np.float64(uu))
        need(abs(pd - tgt[0]) < 1e-9 and abs(qd - tgt[1]) < 1e-9)
    m = math.sqrt(0.5); xs = sorted([0.0625/(m*(m + 1)), 0.0625/(m*(m - 1))])
    need(abs(xs[0] - (-1 - math.sqrt(2))/8) < 1e-12 and abs(xs[1] - (-1 + math.sqrt(2))/8) < 1e-12)
    out.append("CHECK erratum exhibits: (-11,4) crosses at u=1/4 with x=(-1+-sqrt2)/8; (-11,-8) at u=-1/5")
    # thread: u < -1/2, double root of the cubic with complex-conjugate s
    u = rng.uniform(-2.2, -0.55, 500); pd, qd = dcurve(u)
    need(np.max((4*u + 2)**2 - 12*u*u*(pd - 1)) < 0)      # the two c sharing u, so their s, are complex
    L = (pd - 1)**2 - 12*qd; d1 = D1(pd, qd)
    sc = np.abs(d1*u**3) + np.abs(L*u) + np.abs(4*qd) + 1
    need(np.max(np.abs(d1*u**3 + L*u - 4*qd)/sc) < 1e-9)
    need(np.max(np.abs(3*d1*u*u + L)/sc) < 1e-9 and d1.min() > 0)
    pd, qd = dcurve(np.float64(-1.0))
    need(abs(pd - 7/3) < 1e-12 and abs(qd - 8/27) < 1e-12)
    out.append("CHECK u < -1/2: double root with (2u+1) < 0, conjugate s: a real thread, no real sheet"
               "  [e.g. (7/3, 8/27): (16/27)(u+1)^2(u-2)]")
    for uu in (-0.5, 1.0):
        pd, qd = dcurve(np.float64(uu)); need(abs(pd - 1) < 1e-12 and abs(qd) < 1e-12)
    out.append("CHECK the crossing curve meets the contracted line over (1,0) at u = -1/2 (pinch) and u = 1")
    ph, qh = 7/3, 4/27; w = ph - 1
    need(abs(D1(ph, qh)) < 1e-12 and abs(w*w - 12*qh) < 1e-12 and abs(D2(ph, qh)) < 1e-12)
    need(abs(3*w*w - 2*w - 18*qh) < 1e-12 and abs(-18*w + 16 + 54*qh) < 1e-12)
    need(abs((6*w - 2)*54 - 18*18) < 1e-9)                # Hessian of Delta1 degenerate there,
    need(abs(D1(ph + 0.3, qh + 0.1) - 0.027) < 1e-12)       # and 27 t^3 along its kernel (3, 1): a cusp
    out.append("CHECK (7/3, 4/27): Delta1 = linear coefficient = 0, constant = -16/27; "
               "singular point (cusp) of Delta1 = 0; no sheet above it")
    return out


# ---------------------------------------------------------------- sampling
def build_cells(h):
    du, dt, e = (U_MAX - U_MIN)/NU, 1.0/NT, 1e-3
    u0 = U_MIN + du*np.arange(NU); t0 = dt*np.arange(NT)
    sg = np.array([1.0, -1.0])[:, None, None]

    def corner(uu, tt):
        U = np.broadcast_to(uu[None, :, None], (2, NU, NT))
        T = np.broadcast_to(tt[None, None, :], (2, NU, NT))
        p, q, _ = param(U, T, sg)
        return p, q, U

    def dist(a, b):
        return np.sqrt(((a[0] - b[0])/HP)**2 + ((a[1] - b[1])/HP)**2 + ((a[2] - b[2])*HY/UH)**2)

    with np.errstate(all='ignore'):
        ul, uh_, tl, th = u0 + e*du, u0 + (1 - e)*du, t0 + e*dt, t0 + (1 - e)*dt
        c0, c1, c2, c3 = corner(ul, tl), corner(uh_, tl), corner(ul, th), corner(uh_, th)
        qs = np.nan_to_num(np.stack([c[1] for c in (c0, c1, c2, c3)]), nan=1e30, posinf=1e30, neginf=-1e30)
        alive = ~((qs > Q_MAX + 0.5).all(0) | (qs < Q_MIN - 0.5).all(0))
        Lu = np.nan_to_num(np.maximum(dist(c0, c1), dist(c2, c3)), nan=1e9, posinf=1e9)
        Lt = np.nan_to_num(np.maximum(dist(c0, c2), dist(c1, c3)), nan=1e9, posinf=1e9)
    nu = np.clip(np.ceil(1.08*Lu/h), 1, NCAP).astype(np.int64)
    nt = np.clip(np.ceil(1.08*Lt/h), 1, NCAP).astype(np.int64)
    b, iu, it = np.nonzero(alive)
    return u0[iu], t0[it], np.where(b == 0, 1.0, -1.0), nu[alive], nt[alive], du, dt


def gen(h, hw, label=""):
    """Yield (pos, normal, base payload) batches; sample spacing <= h in world units."""
    cu0, ct0, csg, nu, nt, du, dt = build_cells(h)
    cnt = nu*nt; total = int(cnt.sum())
    print(f"{label}{len(cnt)} cells, {total/1e6:.1f} M samples", flush=True)
    cum = np.cumsum(cnt)
    cuts = np.searchsorted(cum, np.arange(BATCH, total, BATCH))
    bounds = np.unique(np.concatenate([[0], cuts, [len(cnt)]]))
    done, t_start = 0, time.time()
    for a, b in zip(bounds[:-1], bounds[1:]):
        reps = cnt[a:b]; tot = int(reps.sum())
        if tot == 0:
            continue
        cid = np.repeat(np.arange(b - a), reps)
        k = np.arange(tot) - (np.cumsum(reps) - reps)[cid]
        ntc, nuc = nt[a:b][cid], nu[a:b][cid]
        i = k // ntc; j = k - i*ntc
        u = cu0[a:b][cid] + (i + 0.5)/nuc*du
        t = ct0[a:b][cid] + (j + 0.5)/ntc*dt
        with np.errstate(all='ignore'):
            p, q, c = param(u, t, csg[a:b][cid])
            keep = np.isfinite(q) & (q >= Q_MIN) & (q <= Q_MAX)
            u, p, q, c = u[keep], p[keep], q[keep], c[keep]
            u2 = u*u
            nx = (2*(u2 + u)*c - 3*u2*u*c*c)*HP          # q_c
            ny = 2*c*c*UH/HY                              # 2 C^2
            nz = (4*u + 2 - 6*u2*c)*HP                    # p_c
            nn = np.sqrt(nx*nx + ny*ny + nz*nz); nn[nn == 0] = 1.0
            nx, ny, nz = nx/nn, ny/nn, nz/nn
            s = 5 - 3*u - c
            gq = np.rint((np.arctan(s/S0)*(2/math.pi) + 1)*0.5*4095).astype(U32)
            dlev = np.abs(u - LEVEL*np.round(u/LEVEL))*HY/UH
            dsurf = dlev/np.sqrt(np.maximum(1 - ny*ny, 1e-12))
            lnq = (np.clip(1.5 - dsurf/hw, 0, 1)*63).astype(U32)
        pos = np.stack([(p - PC)/HP, u*HY/UH, -(q - QC)/HP], 1).astype(F32)
        nrm = np.stack([nx, ny, nz], 1).astype(F32)
        done += tot
        print(f"\r{label}{100*done/total:5.1f}%  {time.time()-t_start:6.0f}s", end="", flush=True)
        yield pos, nrm, gq | (lnq << 22)
    print(flush=True)


# ---------------------------------------------------------------- rendering
def camera(az, el):
    ca, sa, ce, se = math.cos(az), math.sin(az), math.cos(el), math.sin(el)
    d = np.array([ce*ca, se, ce*sa]); r = np.array([sa, 0.0, -ca]); up = np.array([-se*ca, ce, -se*sa])
    L = -0.35*r + 0.6*up + 0.72*d; L /= np.linalg.norm(L)
    return tuple(v.astype(F32) for v in (r, up, d, L))


def splat_surface(zb, pb, W, S, cam, pos, nrm, base):
    r, up, d, L = cam
    X = W*0.5 + S*(pos @ r); Y = W*0.5 - S*(pos @ up)
    z = (-(pos @ d)).astype(F32, copy=False)
    sh = (0.26 + 0.74*np.abs(nrm @ L))*(0.8 + 0.2*np.abs(nrm @ d))
    pl = base | ((np.clip(sh, 0, 1)*1023).astype(U32) << 12)
    ix = np.floor(X - 0.5).astype(np.int64); iy = np.floor(Y - 0.5).astype(np.int64)
    for dy in (0, 1):
        jy = np.clip(iy + dy, 0, W - 1)*W
        for dx in (0, 1):
            idx = jy + np.clip(ix + dx, 0, W - 1)
            np.minimum.at(zb, idx, z)
            m = zb[idx] == z
            pb[idx[m]] = pl[m]


def splat_overlay(zb, pb, W, S, cam, pts, radius, cid, bias):
    r, up, d, _ = cam
    pts = pts.astype(F32)
    ix = np.floor(W*0.5 + S*(pts @ r)).astype(np.int64)
    iy = np.floor(W*0.5 - S*(pts @ up)).astype(np.int64)
    z = (-(pts @ d) - bias).astype(F32)
    val = U32(0x80000000 | cid)
    R = int(math.ceil(radius))
    for dy in range(-R, R + 1):
        for dx in range(-R, R + 1):
            if dx*dx + dy*dy > radius*radius:
                continue
            jx, jy = ix + dx, iy + dy
            ok = (jx >= 0) & (jx < W) & (jy >= 0) & (jy < W)
            idx = jy[ok]*W + jx[ok]; zz = z[ok]
            np.minimum.at(zb, idx, zz)
            pb[idx[zb[idx] == zz]] = val


def w3(p, q, u):
    p, q, u = np.broadcast_arrays(np.asarray(p, float), np.asarray(q, float), np.asarray(u, float))
    return np.stack([(p - PC)/HP, u*HY/UH, -(q - QC)/HP], 1)


def resample(pts, step):
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    n = max(2, int(cum[-1]/step) + 1)
    sa = np.linspace(0, cum[-1], n)
    return np.stack([np.interp(sa, cum, pts[:, k]) for k in range(3)], 1)


def overlays(S, W):
    step = 0.5/S
    rb, rl, rc = max(1.0, W*0.00022), max(1.2, W*0.00045), max(1.5, W*0.0007)
    rd = max(4.0, W*0.0028)
    items = []
    edges = []
    for ax in range(3):
        o = [k for k in range(3) if k != ax]
        for sa in (-1, 1):
            for sb in (-1, 1):
                a = np.zeros(3); b = np.zeros(3)
                a[o[0]] = b[o[0]] = sa; a[o[1]] = b[o[1]] = sb; a[ax], b[ax] = -1, 1
                a[1] *= HY; b[1] *= HY
                edges.append(resample(np.stack([a, b]), step))
    items.append((np.concatenate(edges), rb, OV_BOX, 0.0))
    vline = lambda p, q: resample(w3([p, p], [q, q], [U_MIN, U_MAX]), step)
    # fibre lines over the two erratum exhibits; dotted line over the hole
    items.append((np.concatenate([vline(-11, 4), vline(-11, -8)]), rb, OV_GHOST, 0.0))
    hole = vline(7/3, 4/27); kd = max(1, int(0.02/step))
    items.append((hole[(np.arange(len(hole)) // kd) % 2 == 0], rl, OV_GHOST, 0.0))
    # the contracted critical line {C=0} -> (1,0)
    items.append((vline(1, 0), rl, OV_LINE, 0.008))
    # the double curve: thread (u<-1/2) and crossing (u>-1/2)
    with np.errstate(all='ignore'):
        for a, b in ((U_MIN, -0.5), (-0.5, -1e-3), (1e-3, U_MAX)):
            u = np.linspace(a, b, 40001); p, q = dcurve(u)
            idx = np.flatnonzero((p >= P_MIN) & (p <= P_MAX) & (q >= Q_MIN) & (q <= Q_MAX))
            if len(idx) == 0:
                continue
            for run in np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1):
                if len(run) >= 2:
                    items.append((resample(w3(p[run], q[run], u[run]), step), rc, OV_CURVE, 0.008))
    dots = w3([1, 1, -11, -11, -11, -11], [0, 0, 4, 4, -8, -8], [-0.5, 1, 0.25, -0.5, -0.2, 0.4])
    items.append((dots, rd*1.35, OV_RING, 0.030))
    items.append((dots, rd, OV_DOT, 0.035))
    return items


def box_blur(a, r):
    for ax in (0, 1):
        pad = [(0, 0), (0, 0)]; pad[ax] = (r + 1, r)
        c = np.cumsum(np.pad(a, pad, mode='edge'), axis=ax, dtype=np.float64)
        n = a.shape[ax]
        a = ((np.take(c, np.arange(2*r + 1, 2*r + 1 + n), axis=ax)
              - np.take(c, np.arange(n), axis=ax))/(2*r + 1)).astype(F32)
    return a


def compose(zbuf, pay, W):
    N = W//2
    zb, pb = zbuf.reshape(W, W), pay.reshape(W, W)
    out = np.empty((N, N, 3), F32); zf = np.empty((N, N), F32); cov = np.empty((N, N), F32)
    ST = 240
    for y0 in range(0, W, ST):
        z, pw = zb[y0:y0 + ST], pb[y0:y0 + ST]
        h = z.shape[0]
        emp = ~np.isfinite(z)
        sh = ((pw >> 12) & 0x3FF).astype(F32)/1023
        ln = ((pw >> 22) & 0x3F).astype(F32)/63
        rgb = LUT[pw & 0xFFF]
        rgb *= (sh*(1 - 0.45*ln))[..., None]
        ov = (pw >> 31).astype(bool)
        rgb[ov] = OVC[pw[ov] & 7]
        rgb[emp] = BG
        sl = slice(y0//2, (y0 + h)//2)
        out[sl] = rgb.reshape(h//2, 2, N, 2, 3).mean(axis=(1, 3))
        zf[sl] = np.where(emp, F32(ZFAR), z).reshape(h//2, 2, N, 2).mean(axis=(1, 3))
        cov[sl] = (~emp & ~ov).astype(F32).reshape(h//2, 2, N, 2).mean(axis=(1, 3))
    r = max(2, int(N*0.012))
    occ = np.clip((zf - box_blur(box_blur(zf, r), r))/0.18, 0, 1)      # depth darkening
    fog = np.clip((zf + 1.6)/3.2, 0, 1)
    out *= (1 - cov*(1 - (1 - 0.5*occ)*(1 - 0.22*fog)))[..., None]
    return (np.clip(out, 0, 1)*255 + 0.5).astype(np.uint8)


def render(batches, views, W):
    S = W*0.5*FIT
    cams = [camera(az, el) for az, el in views]
    bufs = [(np.full(W*W, np.inf, F32), np.zeros(W*W, U32)) for _ in views]
    for pos, nrm, base in batches:
        for cam, (zb, pb) in zip(cams, bufs):
            splat_surface(zb, pb, W, S, cam, pos, nrm, base)
    items = overlays(S, W)
    imgs = []
    for cam, (zb, pb) in zip(cams, bufs):
        for pts, rad, cid, bias in items:
            splat_overlay(zb, pb, W, S, cam, pts, rad, cid, bias)
        imgs.append(compose(zb, pb, W))
    return imgs


def write_png(path, img, dpi=None):
    H, W, _ = img.shape
    d = img.copy(); d[:, 1:, :] -= img[:, :-1, :]                     # PNG filter 1 (Sub)
    raw = np.empty((H, 1 + 3*W), np.uint8); raw[:, 0] = 1; raw[:, 1:] = d.reshape(H, 3*W)

    def chunk(tag, data):
        return struct.pack('>I', len(data)) + tag + data + struct.pack('>I', zlib.crc32(tag + data) & 0xffffffff)
    blob = b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', W, H, 8, 2, 0, 0, 0))
    if dpi:
        ppm = int(round(dpi/0.0254)); blob += chunk(b'pHYs', struct.pack('>IIB', ppm, ppm, 1))
    blob += chunk(b'IDAT', zlib.compress(raw.tobytes(), 6)) + chunk(b'IEND', b'')
    with open(path, 'wb') as f:
        f.write(blob)


# ---------------------------------------------------------------- loop workers
_G = {}


def _init(cache, W):
    for k in ('pos', 'nrm', 'base'):
        _G[k] = np.load(os.path.join(cache, k + '.npy'), mmap_mode='r')
    _G['W'] = W


def _chunks():
    n = len(_G['base'])
    for a in range(0, n, 1_500_000):
        b = min(n, a + 1_500_000)
        yield np.asarray(_G['pos'][a:b]), np.asarray(_G['nrm'][a:b]), np.asarray(_G['base'][a:b])


def _frame(job):
    k, az, el, path = job
    write_png(path, render(_chunks(), [(az, el)], _G['W'])[0])
    return k


def make_loop(out, px, nframes, workers, keep):
    W = 2*px; S = W*0.5*FIT
    cache, fdir = os.path.join(out, '_cache'), os.path.join(out, '_frames')
    os.makedirs(cache, exist_ok=True); os.makedirs(fdir, exist_ok=True)
    P, Nn, Bb = [], [], []
    for pos, nrm, base in gen(0.9/S, max(W*0.00045, 1.1)/S, "loop samples: "):
        P.append(pos); Nn.append(nrm); Bb.append(base)
    np.save(os.path.join(cache, 'pos.npy'), np.concatenate(P))
    np.save(os.path.join(cache, 'nrm.npy'), np.concatenate(Nn))
    np.save(os.path.join(cache, 'base.npy'), np.concatenate(Bb))
    del P, Nn, Bb
    jobs = []
    for k in range(nframes):
        th = 2*math.pi*k/nframes
        jobs.append((k, AZ0 + th, EL*math.cos(th), os.path.join(fdir, f"f{k:04d}.png")))
    t0 = time.time(); done = 0
    try:
        if workers < 2:
            raise RuntimeError("sequential requested")
        import multiprocessing as mp
        with mp.get_context('spawn').Pool(workers, initializer=_init, initargs=(cache, W)) as pool:
            for _ in pool.imap_unordered(_frame, jobs):
                done += 1
                print(f"\rframes {done}/{nframes}  {time.time()-t0:5.0f}s", end="", flush=True)
    except Exception as ex:
        print(f"\n(frames in this process: {ex})", flush=True)
        _init(cache, W)
        for job in jobs:
            if not os.path.exists(job[3]):
                _frame(job)
            done += 1
            print(f"\rframes {done}/{nframes}  {time.time()-t0:5.0f}s", end="", flush=True)
    print(flush=True)
    pat = os.path.join(fdir, "f%04d.png")
    mp4, gif = os.path.join(out, "sheets-turn.mp4"), os.path.join(out, "sheets-turn.gif")
    cmds = [['ffmpeg', '-y', '-loglevel', 'error', '-framerate', '30', '-i', pat, '-c:v', 'libx264',
             '-pix_fmt', 'yuv420p', '-crf', '16', '-movflags', '+faststart', mp4],
            ['ffmpeg', '-y', '-loglevel', 'error', '-framerate', '30', '-i', pat, '-vf',
             'fps=15,scale=480:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=128[p];'
             '[b][p]paletteuse=dither=bayer:bayer_scale=3', '-loop', '0', gif]]
    ok = True
    for cmd in cmds:
        try:
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                ok = False; print("ffmpeg failed:", r.stderr.strip()[:500])
            else:
                print("wrote", cmd[-1])
        except Exception as ex:
            ok = False; print("ffmpeg not run:", ex)
    shutil.rmtree(cache, ignore_errors=True)
    if ok and not keep:
        shutil.rmtree(fdir, ignore_errors=True)
    else:
        print("frames kept in", fdir)


CAPTION = """## Where two sheets seem to merge

![sheets](pieces/sheets.png)

From below: [`pieces/sheets-under.png`](pieces/sheets-under.png) · turning: [`pieces/sheets-turn.gif`](pieces/sheets-turn.gif)

Source: [`src/sheets.py`](src/sheets.py)

The 3:1 cover of the Alpöge Keller map, as the real surface Δ₁·u³ + ((p−1)² − 12q)·u − 4q = 0.
Horizontal: the target's invariants p = 1 + F₂F₃ and q = F₁F₃² (window p ∈ [−12, 4], q ∈ [−9.5, 6.5], one scale).
Vertical: u = 1 + xy ∈ [−2.25, 2.25]. Colour: the other source invariant s = x²z, as arctan(s/4).
Level lines: u = k/4; each is a singular plane cubic.

- White curve: the lift of {Δ₂ = 0}. For u > −1/2 two sheets pass through each other in different
  colours: two source points with the same u and different s. The fibre is still three. This is the locus
  that releases v0.1.0 and v0.1.1 counted as two (erratum v0.1.2).
- The crossing closes in a pinch at (p, q, u) = (1, 0, −1/2). Below it the same curve continues as a
  thread with no surface around it: there the two points sharing u are complex conjugates.
- Yellow line: the critical line {C = 0}, contracted by G to (1, 0); the surface contains the whole
  vertical line over that point. The white curve meets it at u = −1/2 and at u = 1, the u-values of
  the collision F(±1, ∓3/2, 13/2) = F(0, 0, −1/4).
- Where the surface leaves the box upward and downward it is following {Δ₁ = 0}: two sheets going to
  infinity together. Dotted line: (7/3, 4/27), the cusp of that curve, over which no sheet remains
  (the missed curve Γ).
- Dots and thin lines at p = −11: the erratum's exhibits (−11, 4) and (−11, −8). Each vertical line
  meets the surface at two heights, once in a crossing: 1 + 2 = 3 points.

Credit: the map is Levent Alpöge's (2026-07-19). Its S₃ monodromy, and that its discriminant is not
a square, are MathOverflow 513387's and A. Lou's; the image and the fibre counts {3, 1, 0} are
ulam.ai's, found independently by Mayner and Shaska; that the three u sum to zero is the trace
identity Mayner recorded in the coordinate x and Shaska in his coordinate s. Ours is only the
coordinate: the cubic written in u. Drawn in floating point; characteristic zero only.

Derived for this piece and checked numerically by the script, not certified in 05oz/certify:
the closed form of the double curve, p = 1 + 2(2u+1)(u−1)/(3u²), q = 2(2u+1)(u−1)²/(27u³);
that it is a real crossing exactly for u > −1/2 and a thread for u < −1/2; and the cusp of Δ₁ = 0 at (7/3, 4/27).

"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='pieces')
    ap.add_argument('--still', type=int, default=3600, help='still size in pixels (even)')
    ap.add_argument('--frame-px', type=int, default=960, help='loop frame size in pixels (even)')
    ap.add_argument('--frames', type=int, default=180)
    ap.add_argument('--workers', type=int, default=min(6, max(1, (os.cpu_count() or 2) - 2)))
    ap.add_argument('--no-still', action='store_true')
    ap.add_argument('--no-loop', action='store_true')
    ap.add_argument('--keep-frames', action='store_true')
    ap.add_argument('--quick', action='store_true', help='small test render')
    a = ap.parse_args()
    if a.quick:
        a.still, a.frame_px, a.frames = 1200, 480, 48
    a.still -= a.still % 2; a.frame_px -= a.frame_px % 2
    os.makedirs(a.out, exist_ok=True)
    lines = checks()
    print("\n".join(lines), flush=True)
    if not a.no_still:
        W = 2*a.still; S = W*0.5*FIT
        imgs = render(gen(0.9/S, max(W*0.00045, 1.1)/S, "still samples: "),
                      [(AZ0, EL), (AZ0 + math.pi, -EL)], W)
        for name, img in zip(("sheets.png", "sheets-under.png"), imgs):
            write_png(os.path.join(a.out, name), img, dpi=a.still/12.0)
            print("wrote", os.path.join(a.out, name), flush=True)
        del imgs
    if not a.no_loop:
        make_loop(a.out, a.frame_px, a.frames, a.workers, a.keep_frames)
    with open(os.path.join(a.out, "sheets.md"), "w", encoding="utf-8") as f:
        f.write(CAPTION + "Checks printed by this run:\n\n" + "\n".join("    " + l for l in lines) + "\n")
    print("wrote", os.path.join(a.out, "sheets.md"))


if __name__ == "__main__":
    main()
