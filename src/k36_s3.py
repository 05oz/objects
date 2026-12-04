#!/usr/bin/env python3
"""Every chain stops at five -- G72 (Certify Part O) drawn in the 3-sphere.

Needs Python 3 and numpy; ffmpeg for the video; a browser for the page.
Usage:  python3 k36_s3.py [path/to/k36_N72.json] [--out DIR] [--quick]
"""
import argparse, cmath, hashlib, json, math, os, subprocess, struct, sys, time, zlib
import numpy as np

SHA256 = "3c8dc5150b6efd58093aa4724f14d78f9608a7afac49b0099b377e273a9911c3"
DOI = "10.5281/zenodo.24550669"
S = [(0, 2), (2, 0), (2, 1), (2, 2), (3, 0), (5, 1), (6, 1), (6, 2), (8, 0),
     (8, 1), (9, 2), (10, 0), (10, 1), (11, 0), (11, 1), (11, 2), (12, 2),
     (14, 1), (15, 2), (16, 1), (18, 0), (19, 0), (19, 1), (21, 1), (21, 2)]
N = 72
C0 = np.array([0.10, 0.30, 0.80])   # arcs through few 4-cells
C1 = np.array([1.00, 0.62, 0.22])   # arcs through many 4-cells
FLOOR = 0.18                        # light of an arc that carries no 4-cell
DIST, EXTENT = 14.0, 7.0            # camera distance, width of the view
BEATS = 6                           # pulses per loop of the video


def vid(x, y):
    return 3 * (x % 24) + (y % 3)


def die(msg):
    print("STOP: " + msg)
    sys.exit(1)


def get_graph(path):
    built = sorted((vid(x, y), vid(x + a, y + b))
                   for x in range(24) for y in range(3) for (a, b) in S)
    cands = [path] if path else ["k36/certificates/k36_N72.json",
                                 "certificates/k36_N72.json", "k36_N72.json",
                                 "../certify/k36/certificates/k36_N72.json"]
    for p in cands:
        if p and os.path.isfile(p):
            raw = open(p, "rb").read()
            w = json.loads(raw)
            arcs = sorted((int(u), int(v)) for u, v in w["arcs"])
            if arcs != built:
                die("the arc list in %s is not Cay(Z24 x Z3, S) of note.md section 3" % p)
            ok = hashlib.sha256(raw).hexdigest() == SHA256
            shown = p.replace(os.sep, "/")      # name the file as the certify repository does, never a local path
            cut = shown.rfind("k36/certificates/")
            shown = shown[cut:] if cut >= 0 else os.path.basename(p)
            src = "certificate %s; SHA-256 %s" % (
                shown, "matches note.md section 4" if ok else
                "DIFFERS from note.md section 4 (the arc set still equals the construction)")
            print(src)
            return built, src
    if path:
        die("no such file: %s" % path)
    src = ("certificate file not found; graph rebuilt from the connection set S "
           "printed in note.md section 3")
    print(src)
    return built, src


def analyse(arcs):
    """Recount everything the picture relies on. Stops if G72 is not what the note says."""
    out = [0] * N
    inn = [0] * N
    for u, v in arcs:
        if u == v or (out[v] >> u) & 1 or (out[u] >> v) & 1:
            die("not an oriented graph")
        out[u] |= 1 << v
        inn[v] |= 1 << u
    if any(bin(x).count("1") != 25 for x in out + inn):
        die("not 25-regular")
    full = (1 << N) - 1
    non = [full & ~(out[u] | inn[u] | (1 << u)) for u in range(N)]
    for u in range(N):
        for v in range(u + 1, N):
            if (non[u] >> v) & 1 and (non[u] & non[v]):
                die("three pairwise non-adjacent vertices found")
    f = [0] * (N + 2)
    tt5 = []

    def rec(chain, cand):
        k = len(chain)
        f[k] += 1
        if k == 5:
            tt5.append(tuple(chain))
        c = cand
        while c:
            v = c.bit_length() - 1
            c &= ~(1 << v)
            rec(chain + [v], cand & out[v])

    for v in range(N):
        rec([v], out[v])
    if f[6] != 0 or f[5] == 0:
        die("largest transitive tournament is not on 5 vertices")
    return f[1:7], tt5


def cell_loads(arcs, tt5):
    gen_of = {s: i for i, s in enumerate(S)}

    def gi(u, v):
        return gen_of[((v // 3 - u // 3) % 24, (v % 3 - u % 3) % 3)]

    load = {}
    for ch in tt5:
        for i in range(5):
            for j in range(i + 1, 5):
                key = (ch[i], ch[j])
                load[key] = load.get(key, 0) + 1
    gl = [load.get((0, vid(a, b)), 0) for (a, b) in S]
    for u, v in arcs:
        if load.get((u, v), 0) != gl[gi(u, v)]:
            die("4-cell counts are not translation-invariant")
    heat = np.array([gl[gi(u, v)] for u, v in arcs], float) / max(gl)
    return gl, heat


def spectral_pair():
    """The two characters with the largest |eigenvalue| that together separate all 72 vertices."""
    def ph(c, x, y):
        return (c[0] * x + 8 * c[1] * y) % 24          # phase, in 24ths of a turn

    chars = [(j, k) for j in range(24) for k in range(3) if (j, k) != (0, 0)]
    lam = {c: sum(cmath.exp(2j * math.pi * ph(c, a, b) / 24) for a, b in S) for c in chars}
    order = sorted(chars, key=lambda c: (-round(abs(lam[c]), 9), c))
    for i, a in enumerate(order):
        for b in order[i + 1:]:
            if len({(ph(a, x, y), ph(b, x, y)) for x in range(24) for y in range(3)}) == N:
                P = np.zeros((N, 4))
                for x in range(24):
                    for y in range(3):
                        t1 = 2 * math.pi * ph(a, x, y) / 24
                        t2 = 2 * math.pi * ph(b, x, y) / 24
                        P[vid(x, y)] = [math.cos(t1), math.sin(t1), math.cos(t2), math.sin(t2)]
                return a, b, abs(lam[a]), abs(lam[b]), P / math.sqrt(2)
    die("no pair of characters separates the vertices")


def build_points(P, arcs, heat, n):
    """n samples on each great-circle arc of S^3, equally spaced in arc length."""
    U = np.array([u for u, v in arcs])
    W = np.array([v for u, v in arcs])
    Pu, Pv = P[U].astype(np.float32), P[W].astype(np.float32)
    om = np.arccos(np.clip((P[U] * P[W]).sum(1), -1.0, 1.0))
    if om.min() < 1e-6 or om.max() > math.pi - 1e-6:
        die("an arc joins coincident or antipodal points")
    t = (np.arange(n) + 0.5) / n
    A = len(arcs)
    pts = np.empty((A * n, 4), np.float32)
    for i0 in range(0, A, 150):
        i1 = min(A, i0 + 150)
        o = om[i0:i1, None]
        a = (np.sin((1 - t)[None, :] * o) / np.sin(o)).astype(np.float32)
        b = (np.sin(t[None, :] * o) / np.sin(o)).astype(np.float32)
        blk = a[:, :, None] * Pu[i0:i1, None, :] + b[:, :, None] * Pv[i0:i1, None, :]
        pts[i0 * n:i1 * n] = blk.reshape(-1, 4)
    u = np.tile(t.astype(np.float32), A)
    e = np.repeat((om / n) * (FLOOR + (1 - FLOOR) * heat), n).astype(np.float32)
    h = np.repeat(heat, n).astype(np.float32)
    return pts, u, e, h


def view(d, uph):
    d = np.array(d, float)
    d /= np.linalg.norm(d)
    r = np.cross(np.array(uph, float), d)
    r /= np.linalg.norm(r)
    return np.array([r, np.cross(d, r), d])


def project(pts, R, V, size):
    q = pts @ R.T
    den = 1.0 - q[:, 3]
    ok = den > 1e-3
    den = np.maximum(den, 1e-3)
    c = (q[:, :3] / den[:, None]) @ V.T.astype(np.float32)
    z = DIST - c[:, 2]
    ok &= z > 1.0
    k = (size / EXTENT) * DIST / np.maximum(z, 1.0)
    px = 0.5 * size + k * c[:, 0]
    py = 0.5 * size - k * c[:, 1]
    ok &= (px >= 0) & (px < size - 1) & (py >= 0) & (py < size - 1)
    return px, py, ok


def splat(E, EH, px, py, ee, hh, size):
    x0 = px.astype(np.int64)
    y0 = py.astype(np.int64)
    fx = px - x0
    fy = py - y0
    idx = y0 * size + x0
    n = size * size
    for d, wgt in ((0, (1 - fx) * (1 - fy)), (1, fx * (1 - fy)),
                   (size, (1 - fx) * fy), (size + 1, fx * fy)):
        w = (ee * wgt).astype(np.float64)
        E += np.bincount(idx + d, weights=w, minlength=n)
        EH += np.bincount(idx + d, weights=w * hh, minlength=n)


_T = {}


def transfer(size):
    if size not in _T:
        fy = np.fft.fftfreq(size)[:, None]
        fx = np.fft.rfftfreq(size)[None, :]
        r2 = fx * fx + fy * fy
        g = lambda s: np.exp(-2 * math.pi ** 2 * s * s * r2)
        _T.clear()
        _T[size] = 0.6 * g(size / 1500.0) + 0.5 * g(size / 350.0) + 0.3 * g(size / 70.0)
    return _T[size]


def finish(E, EH, size, ref):
    T = transfer(size)
    E = np.fft.irfft2(np.fft.rfft2(E.reshape(size, size)) * T, s=(size, size))
    EH = np.fft.irfft2(np.fft.rfft2(EH.reshape(size, size)) * T, s=(size, size))
    np.maximum(E, 0, out=E)
    np.maximum(EH, 0, out=EH)
    if ref is None:
        ref = float(np.percentile(E[::2, ::2], 99.0))
        if ref <= 0:
            ref = 1.0
    rgb = (E[:, :, None] * C0 + EH[:, :, None] * (C1 - C0)) / ref
    np.maximum(rgb, 0, out=rgb)
    img = (1.0 - np.exp(-1.8 * rgb)) ** (1 / 2.2)
    return (img * 255 + 0.5).astype(np.uint8), ref


def frame(geom, verts, ang, tau, V, size, ref):
    pts, u, e, h = geom
    c, s = math.cos(ang), math.sin(ang)
    R = np.array([[c, 0, 0, -s], [0, 1, 0, 0], [0, 0, 1, 0], [s, 0, 0, c]], np.float32)
    E = np.zeros(size * size)
    EH = np.zeros(size * size)
    px, py, ok = project(pts, R, V, size)
    fc = np.mod(u - np.float32(tau), np.float32(1.0))
    ee = e * (0.30 + 1.9 * fc ** 3)          # dim at the tail, bright at the head
    splat(E, EH, px[ok], py[ok], ee[ok], h[ok], size)
    px, py, ok = project(verts, R, V, size)
    m = int(ok.sum())
    splat(E, EH, px[ok], py[ok], np.full(m, 0.05 * size / 1080.0), np.full(m, 0.5), size)
    return finish(E, EH, size, ref)


def write_png(path, rgb):
    H, W, _ = rgb.shape
    raw = np.zeros((H, W * 3 + 1), np.uint8)
    raw[:, 1:] = rgb.reshape(H, W * 3)

    def chunk(t, d):
        return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xffffffff)

    with open(path, "wb") as fh:
        fh.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", W, H, 8, 2, 0, 0, 0))
                 + chunk(b"IDAT", zlib.compress(raw.tobytes(), 6)) + chunk(b"IEND", b""))
    print("wrote", path)


def video(path, geom, verts, V, size, frames, fps):
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
           "-s", "%dx%d" % (size, size), "-r", str(fps), "-i", "-", "-an",
           "-c:v", "libx264", "-preset", "slow", "-crf", "15", "-pix_fmt", "yuv420p",
           "-movflags", "+faststart", path]
    try:
        p = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    except OSError:
        print("ffmpeg not found; video skipped")
        return
    ref = None
    t0 = time.time()
    try:
        for k in range(frames):
            img, ref = frame(geom, verts, 2 * math.pi * k / frames, BEATS * k / frames, V, size, ref)
            p.stdin.write(img.tobytes())
            if k % 20 == 0:
                print("  frame %d/%d  (%.0f s)" % (k, frames, time.time() - t0), flush=True)
        p.stdin.close()
    except BrokenPipeError:
        pass
    print("wrote" if p.wait() == 0 else "ffmpeg FAILED on", path)


HTML = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<title>Every chain stops at five - G72 in the 3-sphere</title>
<style>
html,body{margin:0;height:100%;background:#000}
body{display:flex;overflow:hidden}
canvas{display:block}
#stage{position:relative;flex:1 1 auto;min-width:0;overflow:hidden}
#stage canvas{position:absolute;left:0;top:0}
#hud{flex:none;width:clamp(300px,26vw,400px);box-sizing:border-box;overflow-y:auto;padding:22px 22px 20px;border-left:1px solid #16181c;color:#8f98a3;font:12px/1.65 ui-monospace,Menlo,monospace}
#hud b{color:#ece6d8;font-weight:500}
@media (max-width:820px){
html,body{height:auto}
body{display:block;overflow:auto}
#stage{height:62vh;min-height:320px}
#hud{width:auto;overflow:visible;border-left:0;border-top:1px solid #16181c;padding:18px 18px 26px}
}
</style>
<script type="importmap">{"imports":{"three":"https://cdn.jsdelivr.net/npm/three@0.180.0/build/three.module.js","three/addons/":"https://cdn.jsdelivr.net/npm/three@0.180.0/examples/jsm/"}}</script>
</head><body><div id="stage"></div><div id="hud">loading three.js ...</div>
<script>setTimeout(function(){if(!window.__k36)document.getElementById('hud').textContent='Nothing drew: three.js r180 did not load from cdn.jsdelivr.net, or a script error occurred (see the browser console).';},8000);</script>
<script type="module">
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
const D = __DATA__;
const SEG = 56, C0 = D.c0, C1 = D.c1;
const hud = document.getElementById('hud');
const PR = Math.min(window.devicePixelRatio || 1, 2);
const stage = document.getElementById('stage');
const sw = () => Math.max(1, stage.clientWidth), sh = () => Math.max(1, stage.clientHeight);
const renderer = new THREE.WebGLRenderer({antialias:true});
renderer.setPixelRatio(PR); renderer.setSize(sw(), sh()); renderer.setClearColor(0x000000, 1);
stage.appendChild(renderer.domElement);
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(32, sw()/sh(), 0.1, 400);
camera.up.set(0,0,1); camera.position.set(0,-11.0,8.6);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true; controls.target.set(0,0,0);
const R4 = new THREE.Matrix4();
const mats = [];

function lineMat(gain){
  const m = new THREE.ShaderMaterial({
    uniforms:{uR:{value:R4}, uTau:{value:0}, uGain:{value:gain}},
    vertexShader:`
      uniform mat4 uR; attribute float aW; attribute float aU; attribute vec3 aCol;
      varying vec3 vCol; varying float vU; varying float vFade;
      void main(){
        vec4 q = uR * vec4(position, aW);
        float den = max(1.0 - q.w, 1e-4);
        vFade = smoothstep(0.004, 0.08, 1.0 - q.w);
        vCol = aCol; vU = aU;
        gl_Position = projectionMatrix * modelViewMatrix * vec4(q.xyz / den, 1.0);
      }`,
    fragmentShader:`
      uniform float uTau; uniform float uGain;
      varying vec3 vCol; varying float vU; varying float vFade;
      void main(){
        float f = fract(vU - uTau);
        gl_FragColor = vec4(vCol * (uGain * (0.25 + 2.2*f*f*f) * vFade), 1.0);
      }`,
    blending:THREE.AdditiveBlending, depthTest:false, depthWrite:false, transparent:true});
  mats.push(m); return m;
}
function ptMat(col){
  const m = new THREE.ShaderMaterial({
    uniforms:{uR:{value:R4}, uPx:{value:PR}, uCol:{value:new THREE.Vector3(col[0],col[1],col[2])}, uGain:{value:1}},
    vertexShader:`
      uniform mat4 uR; uniform float uPx; attribute float aW; attribute float aSize; varying float vFade;
      void main(){
        vec4 q = uR * vec4(position, aW);
        float den = max(1.0 - q.w, 1e-4);
        vec4 mv = modelViewMatrix * vec4(q.xyz / den, 1.0);
        vFade = smoothstep(0.004, 0.08, 1.0 - q.w);
        gl_PointSize = min(aSize * uPx * 14.0 / (max(-mv.z, 0.5) * den), 90.0);
        gl_Position = projectionMatrix * mv;
      }`,
    fragmentShader:`
      uniform vec3 uCol; uniform float uGain; varying float vFade;
      void main(){
        float r = length(gl_PointCoord - 0.5);
        gl_FragColor = vec4(uCol * (uGain * smoothstep(0.5, 0.05, r) * vFade), 1.0);
      }`,
    blending:THREE.AdditiveBlending, depthTest:false, depthWrite:false, transparent:true});
  mats.push(m); return m;
}
function arcGeometry(list){
  const nv = list.length*SEG*2;
  const pos = new Float32Array(nv*3), w = new Float32Array(nv), uu = new Float32Array(nv), col = new Float32Array(nv*3);
  let i = 0;
  for (const a of list){
    const p = D.P[a.u], q = D.P[a.v];
    let c = 0; for (let k=0;k<4;k++) c += p[k]*q[k];
    const om = Math.acos(Math.max(-1, Math.min(1, c))), so = Math.max(Math.sin(om), 1e-9);
    for (let s=0;s<SEG;s++) for (let e=0;e<2;e++){
      const t = (s+e)/SEG, ca = Math.sin((1-t)*om)/so, cb = Math.sin(t*om)/so;
      pos[3*i] = ca*p[0]+cb*q[0]; pos[3*i+1] = ca*p[1]+cb*q[1]; pos[3*i+2] = ca*p[2]+cb*q[2];
      w[i] = ca*p[3]+cb*q[3]; uu[i] = t;
      col[3*i] = a.col[0]; col[3*i+1] = a.col[1]; col[3*i+2] = a.col[2];
      i++;
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(pos,3));
  g.setAttribute('aW', new THREE.BufferAttribute(w,1));
  g.setAttribute('aU', new THREE.BufferAttribute(uu,1));
  g.setAttribute('aCol', new THREE.BufferAttribute(col,3));
  return g;
}
function ptGeometry(ids, sizes){
  const n = ids.length, pos = new Float32Array(3*n), w = new Float32Array(n), sz = new Float32Array(n);
  for (let i=0;i<n;i++){ const p = D.P[ids[i]]; pos[3*i]=p[0]; pos[3*i+1]=p[1]; pos[3*i+2]=p[2]; w[i]=p[3]; sz[i]=sizes[i]; }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(pos,3));
  g.setAttribute('aW', new THREE.BufferAttribute(w,1));
  g.setAttribute('aSize', new THREE.BufferAttribute(sz,1));
  return g;
}

// the whole graph: 1,800 arcs, light = 4-cells through the arc
const all = [];
for (let i=0;i<D.heat.length;i++){
  const h = D.heat[i], g = D.floor + (1-D.floor)*h;
  all.push({u:D.arcs[2*i], v:D.arcs[2*i+1], col:[(C0[0]+(C1[0]-C0[0])*h)*g, (C0[1]+(C1[1]-C0[1])*h)*g, (C0[2]+(C1[2]-C0[2])*h)*g]});
}
const web = new THREE.LineSegments(arcGeometry(all), lineMat(0.30)); web.frustumCulled = false; scene.add(web);
const ids = [...Array(72).keys()];
const dots = new THREE.Points(ptGeometry(ids, ids.map(()=>3.0)), ptMat([0.8,0.8,0.8])); dots.frustumCulled = false; scene.add(dots);

// one 4-cell at a time
const n0 = D.cells0.length, total = n0*72;
const shift = (v,g) => 3*((Math.floor(v/3)+Math.floor(g/3))%24) + (v%3+g%3)%3;
const cellAt = k => { k = ((k%total)+total)%total; const g = Math.floor(k/n0); return D.cells0[k%n0].map(v=>shift(v,g)); };
const name = v => '(' + Math.floor(v/3) + ',' + (v%3) + ')';
const fmt = n => n.toLocaleString('en-US');
const head = '<b>Every chain stops at five</b><br>' +
  'G72 = Cay(Z24 x Z3, S), Certify Part O, doi:' + D.doi + '. 72 vertices, 1,800 arcs, on the 3-sphere, seen by stereographic projection.<br>' +
  'Transitive tournaments on 1, 2, 3, 4, 5, 6 vertices: <b>' + D.f.map(fmt).join(' &middot; ') + '</b><br>' +
  'Coordinates: characters (' + D.pair[0] + ') and (' + D.pair[1] + '), |eigenvalue| ' + D.lam[0].toFixed(3) + ' and ' + D.lam[1].toFixed(3) + '. Light of an arc: the number of 4-cells through it. Pulses run tail to head.<br>';
const keys = '<br>drag: orbit &nbsp; space: stop/start the 4D rotation &nbsp; left/right: step cells &nbsp; c: auto-step &nbsp; w: hide/show the graph';
let lit = null, litDots = null, kcell = 0;
function showCell(k){
  const c = cellAt(k), list = [];
  for (let i=0;i<5;i++) for (let j=i+1;j<5;j++) list.push({u:c[i], v:c[j], col: j===i+1 ? [1.0,0.97,0.90] : [0.50,0.46,0.40]});
  const g = arcGeometry(list), pg = ptGeometry(c, [9,7.5,6,5,4]);
  if (lit){ lit.geometry.dispose(); lit.geometry = g; litDots.geometry.dispose(); litDots.geometry = pg; }
  else {
    lit = new THREE.LineSegments(g, lineMat(1.5)); lit.frustumCulled = false; scene.add(lit);
    litDots = new THREE.Points(pg, ptMat([1.0,0.95,0.85])); litDots.frustumCulled = false; scene.add(litDots);
  }
  const kk = ((k%total)+total)%total;
  hud.innerHTML = head + 'Lit: 4-cell ' + fmt(kk+1) + ' of ' + fmt(total) + ': <b>' + c.map(name).join(' &rarr; ') + '</b>. No sixth vertex extends it.' + keys;
}
showCell(0);

let composer = null;
try {
  const [a,b,c,d] = await Promise.all([
    import('three/addons/postprocessing/EffectComposer.js'),
    import('three/addons/postprocessing/RenderPass.js'),
    import('three/addons/postprocessing/UnrealBloomPass.js'),
    import('three/addons/postprocessing/OutputPass.js')]);
  const rt = new THREE.WebGLRenderTarget(sw()*PR, sh()*PR, {type:THREE.HalfFloatType, samples:4});
  composer = new a.EffectComposer(renderer, rt);
  composer.addPass(new b.RenderPass(scene, camera));
  composer.addPass(new c.UnrealBloomPass(new THREE.Vector2(sw(), sh()), 0.85, 0.7, 0.0));
  composer.addPass(new d.OutputPass());
} catch (err) {
  console.warn('bloom unavailable, drawing without it', err);
  composer = null;
  for (const m of mats) m.uniforms.uGain.value *= 2.2;
}

let ang = 0, tau = 0, last = performance.now(), spin = true, auto = true, beat = 0;
addEventListener('keydown', e => {
  if (e.code === 'Space'){ spin = !spin; e.preventDefault(); }
  else if (e.code === 'ArrowRight'){ kcell++; showCell(kcell); }
  else if (e.code === 'ArrowLeft'){ kcell--; showCell(kcell); }
  else if (e.key === 'c'){ auto = !auto; }
  else if (e.key === 'w'){ web.visible = !web.visible; }
});
function resize(){   // the drawing fills the stage; the words sit in their own column beside it
  camera.aspect = sw()/sh(); camera.updateProjectionMatrix();
  renderer.setSize(sw(), sh());
  if (composer) composer.setSize(sw(), sh());   // the composer applies the pixel ratio itself
}
const stageObserver = new ResizeObserver(resize);
stageObserver.observe(stage);
function tick(now){
  const dt = Math.min(0.1, (now-last)/1000); last = now;
  if (spin) ang += dt*2*Math.PI/48;
  tau += dt*0.5;
  if (Math.floor(tau) !== beat){ beat = Math.floor(tau); if (auto){ kcell++; showCell(kcell); } }
  const c = Math.cos(ang), s = Math.sin(ang);
  R4.set(c,0,0,-s, 0,1,0,0, 0,0,1,0, s,0,0,c);
  for (const m of mats) if (m.uniforms.uTau) m.uniforms.uTau.value = tau;
  controls.update();
  if (composer) composer.render(); else renderer.render(scene, camera);
  requestAnimationFrame(tick);
}
window.__k36 = true;
requestAnimationFrame(tick);
</script></body></html>
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cert", nargs="?", default=None, help="path to k36_N72.json")
    ap.add_argument("--out", default="pieces")
    ap.add_argument("--size", type=int, default=3600, help="still size in pixels (12 in at 300 dpi)")
    ap.add_argument("--video-size", type=int, default=1080)
    ap.add_argument("--frames", type=int, default=360)
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--no-video", action="store_true")
    ap.add_argument("--quick", action="store_true", help="small still, short small video")
    a = ap.parse_args()
    if a.quick:
        a.size, a.video_size, a.frames = 1600, 720, 180
    a.video_size -= a.video_size % 2
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()

    arcs, src = get_graph(a.cert)
    f, tt5 = analyse(arcs)
    gl, heat = cell_loads(arcs, tt5)
    ca, cb, la, lb, P = spectral_pair()
    cells0 = [list(ch) for ch in tt5 if ch[0] == 0]
    if len(cells0) * N != f[4]:
        die("4-cells are not evenly spread over the vertices")
    print("no three pairwise non-adjacent vertices; transitive tournaments on 1..6 vertices:", f)
    print("coordinates: characters %s and %s, |eigenvalue| %.4f and %.4f" % (ca, cb, la, lb))
    print("4-cells through an arc g -> g+s, by generator s:")
    print("  " + ", ".join("%s:%d" % (s, c) for s, c in zip(S, gl)))

    data = {"P": [[round(float(x), 7) for x in row] for row in P],
            "arcs": [x for uv in arcs for x in uv], "heat": [round(float(h), 6) for h in heat],
            "f": f, "cells0": cells0, "pair": [list(ca), list(cb)], "lam": [la, lb],
            "c0": C0.tolist(), "c1": C1.tolist(), "floor": FLOOR, "doi": DOI}
    hp = os.path.join(a.out, "k36_s3.html")
    open(hp, "w", encoding="utf-8").write(HTML.replace("__DATA__", json.dumps(data)))
    print("wrote", hp)

    cap = os.path.join(a.out, "k36_s3.md")
    open(cap, "w", encoding="utf-8").write(
        "# Every chain stops at five\n\n"
        "G72 = Cay(Z_24 x Z_3, S) of Certify Part O (doi:%s), 72 vertices, 1,800 arcs.\n"
        "Source of the graph: %s.\n\n"
        "Recounted by `k36_s3.py` before drawing: no three pairwise non-adjacent vertices; "
        "transitive tournaments on 1, 2, 3, 4, 5, 6 vertices: %s.\n\n"
        "Layout: vertex g is placed at (chi_a(g), chi_b(g))/sqrt(2) on the 3-sphere in C^2, "
        "where chi_a = %s and chi_b = %s (as (j,k): chi(x,y) = exp(2 pi i (j x/24 + k y/3))) are "
        "the two characters with the largest |eigenvalue| (%.4f, %.4f) that together separate "
        "the 72 vertices. Arcs are great-circle arcs, seen by stereographic projection.\n\n"
        "Light: each arc emits in proportion to its length on the 3-sphere and to %.2f + %.2f * "
        "(4-cells through it / the largest such count); dim at the tail, bright at the head. "
        "4-cells through an arc g -> g+s, by s: %s.\n\n"
        "Chosen, not computed: the two colours, the camera, the glow, the plane of the 4D rotation.\n"
        % (DOI, src, " . ".join(str(x) for x in f), ca, cb, la, lb, FLOOR, 1 - FLOOR,
           ", ".join("%s:%d" % (s, c) for s, c in zip(S, gl))))
    print("wrote", cap)

    verts = P.astype(np.float32)
    geom = build_points(P, arcs, heat, int(1.8 * a.size))
    img, _ = frame(geom, verts, 0.0, 0.0, view((0, -0.788, 0.616), (0, 0, 1)), a.size, None)
    write_png(os.path.join(a.out, "k36_s3.png"), img)
    img, _ = frame(geom, verts, 0.0, 0.0, view((0, 0, 1), (0, 1, 0)), a.size, None)
    write_png(os.path.join(a.out, "k36_s3_axis.png"), img)
    del geom, img
    print("stills done (%.0f s)" % (time.time() - t0))

    if not a.no_video:
        geom = build_points(P, arcs, heat, int(1.8 * a.video_size))
        video(os.path.join(a.out, "k36_s3.mp4"), geom, verts,
              view((0, -0.788, 0.616), (0, 0, 1)), a.video_size, a.frames, a.fps)
    print("done (%.0f s)" % (time.time() - t0))


if __name__ == "__main__":
    main()
