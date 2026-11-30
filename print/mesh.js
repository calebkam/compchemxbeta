/* mesh.js: one clean, watertight mesh for the whole model. Balls, sticks, support pillars and base are combined as a signed distance
   field (a true union, with a small fillet where sticks meet balls) and turned into triangles with surface nets. Writes binary STL and colour PLY. */
(function (root, factory) { if (typeof module === 'object' && module.exports) module.exports = factory(); else root.PrintMesh = factory(); })(typeof self !== 'undefined' ? self : this, function () {
'use strict';
const QUALITY = { draft: { cells: 2.5e6, name: 'Draft' }, standard: { cells: 7e6, name: 'Standard' }, fine: { cells: 16e6, name: 'Fine' } };
function primitives(L) {
  const A = L.atoms, sph = [], cap = [], cone = [], box = [];
  A.forEach((a, i) => sph.push({ c: a.p, r: a.r, id: i }));
  for (const s of L.sticks) cap.push({ a: A[s.a].p, b: A[s.b].p, r: s.r, ia: s.a, ib: s.b, bridge: s.bridge });
  const floor = L.bedZ || 0;
  for (const p of L.supportsPlan || []) { const top = p.top, bot = Math.max(floor - 0.5, p.bottom - (p.onSolid ? 0.3 : 0.6)), tipL = Math.min(2.2, (top - bot) * 0.6); cone.push({ a: [p.x, p.y, bot], b: [p.x, p.y, top - tipL], r: p.rp, tipA: [p.x, p.y, top - tipL], tipB: [p.x, p.y, top], r1: p.rp, r2: p.tip }); }
  if (L.plateBox) box.push(L.plateBox);
  return { sph, cap, cone, box };
}
const sminK = (a, b, k) => { if (k <= 0) return a < b ? a : b; const h = Math.max(k - Math.abs(a - b), 0) / k; return Math.min(a, b) - h * h * k * 0.25; };
function chooseCell(L, quality, stickD) {
  const b = L.bbox, vol = Math.max(1e-6, (b.x + 2) * (b.y + 2) * (b.z + 2)), q = QUALITY[quality] || QUALITY.standard;
  let h = Math.cbrt(vol / q.cells); h = Math.max(0.08, h); const need = (stickD || 2) / 3, coarse = h > need;
  return { h, coarse, stickCells: (stickD || 2) / h };
}
function sdf(L, h, fillet) {
  const P = primitives(L), b = L.bbox, pad = Math.max(2 * h, 1), lo = [b.lo[0] - pad, b.lo[1] - pad, Math.min(0, b.lo[2]) - pad];
  const nx = Math.ceil((b.x + 2 * pad) / h) + 1, ny = Math.ceil((b.y + 2 * pad) / h) + 1, nz = Math.ceil((Math.max(b.hi[2], 0) - lo[2] + pad) / h) + 1, N = nx * ny * nz;
  const g = new Float32Array(N).fill(1e6), own = new Uint16Array(N).fill(65535), k = fillet || 0;
  const at = (i, j, kk) => (kk * ny + j) * nx + i;
  function span(minp, maxp, m) { return [Math.max(0, Math.floor((minp[0] - m - lo[0]) / h)), Math.min(nx - 1, Math.ceil((maxp[0] + m - lo[0]) / h)), Math.max(0, Math.floor((minp[1] - m - lo[1]) / h)), Math.min(ny - 1, Math.ceil((maxp[1] + m - lo[1]) / h)), Math.max(0, Math.floor((minp[2] - m - lo[2]) / h)), Math.min(nz - 1, Math.ceil((maxp[2] + m - lo[2]) / h))]; }
  function run(minp, maxp, m, f, id, kk, idf) {
    const [i0, i1, j0, j1, k0, k1] = span(minp, maxp, m);
    for (let z = k0; z <= k1; z++) { const pz = lo[2] + z * h; for (let y = j0; y <= j1; y++) { const py = lo[1] + y * h; let o = at(i0, y, z); for (let x = i0; x <= i1; x++, o++) { const px = lo[0] + x * h, d = f(px, py, pz); const cur = g[o]; if (d < cur) { g[o] = kk > 0 ? sminK(cur, d, kk) : d; own[o] = id >= 0 ? id : (idf ? idf(px, py, pz) : 65535); } else if (kk > 0 && d - cur < kk) g[o] = sminK(cur, d, kk); } } }
  }
  for (const s of P.sph) { const r = s.r; run([s.c[0] - r, s.c[1] - r, s.c[2] - r], [s.c[0] + r, s.c[1] + r, s.c[2] + r], h * 2 + k, (x, y, z) => Math.hypot(x - s.c[0], y - s.c[1], z - s.c[2]) - r, s.id, k); }
  for (const c of P.cap) { const ab = [c.b[0] - c.a[0], c.b[1] - c.a[1], c.b[2] - c.a[2]], l2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2] || 1;
    run([Math.min(c.a[0], c.b[0]) - c.r, Math.min(c.a[1], c.b[1]) - c.r, Math.min(c.a[2], c.b[2]) - c.r], [Math.max(c.a[0], c.b[0]) + c.r, Math.max(c.a[1], c.b[1]) + c.r, Math.max(c.a[2], c.b[2]) + c.r], h * 2 + k,
      (x, y, z) => { const px = x - c.a[0], py = y - c.a[1], pz = z - c.a[2]; let t = (px * ab[0] + py * ab[1] + pz * ab[2]) / l2; t = t < 0 ? 0 : t > 1 ? 1 : t; return Math.hypot(px - ab[0] * t, py - ab[1] * t, pz - ab[2] * t) - c.r; }, -1, k,
      (x, y, z) => { if (c.bridge) return 65535; const px = x - c.a[0], py = y - c.a[1], pz = z - c.a[2]; return (px * ab[0] + py * ab[1] + pz * ab[2]) / l2 < 0.5 ? c.ia : c.ib; }); }
  for (const c of P.cone) { /* straight pillar then a tapering tip; hard union (no fillet) so the tip stays a clean break-away point */
    run([c.a[0] - c.r, c.a[1] - c.r, c.a[2] - c.r], [c.b[0] + c.r, c.b[1] + c.r, c.b[2] + c.r], h * 2, (x, y, z) => { const t = Math.max(0, Math.min(1, (z - c.a[2]) / ((c.b[2] - c.a[2]) || 1))); return Math.hypot(x - c.a[0], y - c.a[1]) - c.r + 0 * t; }, 65535, 0);
    const ta = c.tipA, tb = c.tipB, hh = tb[2] - ta[2] || 1;
    run([ta[0] - c.r1, ta[1] - c.r1, ta[2]], [tb[0] + c.r1, tb[1] + c.r1, tb[2]], h * 2, (x, y, z) => { const t = Math.max(0, Math.min(1, (z - ta[2]) / hh)), r = c.r1 + (c.r2 - c.r1) * t, dz = z < ta[2] ? ta[2] - z : z > tb[2] ? z - tb[2] : 0; return Math.max(Math.hypot(x - ta[0], y - ta[1]) - r, dz); }, 65535, 0); }
  for (const bx of P.box) { const r = bx.r || 0, c = [(bx.lo[0] + bx.hi[0]) / 2, (bx.lo[1] + bx.hi[1]) / 2, (bx.lo[2] + bx.hi[2]) / 2], e = [(bx.hi[0] - bx.lo[0]) / 2 - r, (bx.hi[1] - bx.lo[1]) / 2 - r, (bx.hi[2] - bx.lo[2]) / 2];
    run(bx.lo, bx.hi, h * 2, (x, y, z) => { const qx = Math.abs(x - c[0]) - e[0], qy = Math.abs(y - c[1]) - e[1], qz = Math.abs(z - c[2]) - e[2], dxy = Math.hypot(Math.max(qx, 0), Math.max(qy, 0)) + Math.min(Math.max(qx, qy), 0) - r; return Math.max(dxy, qz); }, 65535, 0); }
  /* flat bottom: everything below the bed is cut away */
  for (let z = 0; z < nz; z++) { const pz = lo[2] + z * h; if (pz >= 0) break; const o0 = z * nx * ny; for (let o = o0; o < o0 + nx * ny; o++) g[o] = Math.max(g[o], -pz); }
  /* sample at pz slightly above: make the plane exactly z = 0 */
  for (let z = 0; z < nz; z++) { const pz = lo[2] + z * h; if (pz < 0 || pz > h) continue; const o0 = z * nx * ny; for (let o = o0; o < o0 + nx * ny; o++) g[o] = Math.max(g[o], -pz); }
  return { g, own, nx, ny, nz, lo, h };
}
/* Surface nets can pinch where the surface touches itself across a cube face or its diagonal. Resolve every such ambiguous cell by nudging the corner nearest the surface to the other side (a change far below the resolution), repeating until none remain, so the result is a manifold. */
function disambiguate(F) {
  const { g, nx, ny, nz } = F, FACES = [[0, 1, 3, 2], [4, 5, 7, 6], [0, 1, 5, 4], [2, 3, 7, 6], [0, 2, 6, 4], [1, 3, 7, 5]], off = CORN.map(c => c[0] + c[1] * nx + c[2] * nx * ny), vals = new Float32Array(8); let total = 0;
  for (let pass = 0; pass < 10; pass++) {
    let flips = 0;
    for (let z = 0; z < nz - 1; z++) for (let y = 0; y < ny - 1; y++) { let o = (z * ny + y) * nx; for (let x = 0; x < nx - 1; x++, o++) {
      let mask = 0; for (let c = 0; c < 8; c++) { const q = g[o + off[c]]; vals[c] = q; if (q < 0) mask |= 1 << c; } if (mask === 0 || mask === 255) continue;
      let done = false;
      for (const f of FACES) { const a = (mask >> f[0]) & 1, b = (mask >> f[1]) & 1, c2 = (mask >> f[2]) & 1, d = (mask >> f[3]) & 1; if (a === c2 && b === d && a !== b) { const ins = a ? [f[0], f[2]] : [f[1], f[3]], k = vals[ins[0]] > vals[ins[1]] ? ins[0] : ins[1]; g[o + off[k]] = 1e-5; flips++; done = true; break; } }
      if (done) continue;
      let pc = 0; for (let m = mask; m; m &= m - 1) pc++;
      if (pc === 2 && (mask === 0x81 || mask === 0x42 || mask === 0x24 || mask === 0x18)) { const k = [0, 1, 2, 3, 4, 5, 6, 7].filter(c => (mask >> c) & 1).reduce((b, c) => vals[c] > vals[b] ? c : b); g[o + off[k]] = 1e-5; flips++; }
      else if (pc === 6 && (mask === 0x7E || mask === 0xBD || mask === 0xDB || mask === 0xE7)) { const k = [0, 1, 2, 3, 4, 5, 6, 7].filter(c => !((mask >> c) & 1)).reduce((b, c) => vals[c] < vals[b] ? c : b); g[o + off[k]] = -1e-5; flips++; }
    } }
    total += flips; if (!flips) break;
  }
  return total;
}
const CORN = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]], EDGES = [[0, 1], [2, 3], [4, 5], [6, 7], [0, 2], [1, 3], [4, 6], [5, 7], [0, 4], [1, 5], [2, 6], [3, 7]];
function surfaceNets(F, colorOf) {
  const { g, own, nx, ny, nz, lo, h } = F, pos = [], col = [], tri = [], idxA = new Int32Array(nx * ny), idxB = new Int32Array(nx * ny); let prev = idxA, cur = idxB;
  const v = new Float32Array(8);
  const R = [1, nx, nx * ny];
  for (let z = 0; z < nz - 1; z++) {
    cur.fill(-1);
    for (let y = 0; y < ny - 1; y++) for (let x = 0; x < nx - 1; x++) {
      const o = (z * ny + y) * nx + x; let mask = 0;
      for (let c = 0; c < 8; c++) { const q = g[o + CORN[c][0] + CORN[c][1] * nx + CORN[c][2] * nx * ny]; v[c] = q; if (q < 0) mask |= 1 << c; }
      if (mask === 0 || mask === 255) continue;
      let cx = 0, cy = 0, cz = 0, n = 0, em = 0;
      for (let e = 0; e < 12; e++) { const a = EDGES[e][0], b = EDGES[e][1]; if (((mask >> a) & 1) === ((mask >> b) & 1)) continue; const t = v[a] / (v[a] - v[b]); cx += CORN[a][0] + t * (CORN[b][0] - CORN[a][0]); cy += CORN[a][1] + t * (CORN[b][1] - CORN[a][1]); cz += CORN[a][2] + t * (CORN[b][2] - CORN[a][2]); n++; }
      const id = pos.length / 3; pos.push(lo[0] + (x + cx / n) * h, lo[1] + (y + cy / n) * h, lo[2] + (z + cz / n) * h);
      let bi = 0, bv = Infinity; for (let c = 0; c < 8; c++) if (Math.abs(v[c]) < bv) { bv = Math.abs(v[c]); bi = c; }
      const oc = own[o + CORN[bi][0] + CORN[bi][1] * nx + CORN[bi][2] * nx * ny], cc = colorOf(oc); col.push(cc[0], cc[1], cc[2]);
      cur[y * nx + x] = id;
      /* faces: one quad for each of the three edges leaving the corner (x,y,z) that crosses the surface */
      const get = (dx, dy, dz) => { if (dz === 0) return cur[(y - dy) * nx + (x - dx)]; return prev[(y - dy) * nx + (x - dx)]; };
      if (((mask & 1) !== 0) !== ((mask & 2) !== 0) && y > 0 && z > 0) { const a = id, b = get(0, 1, 0), c = get(0, 0, 1), d = get(0, 1, 1); quad(tri, a, b, d, c, (mask & 1) !== 0); }
      if (((mask & 1) !== 0) !== ((mask & 4) !== 0) && x > 0 && z > 0) { const a = id, b = get(1, 0, 0), c = get(0, 0, 1), d = get(1, 0, 1); quad(tri, a, c, d, b, (mask & 1) !== 0); }
      if (((mask & 1) !== 0) !== ((mask & 16) !== 0) && x > 0 && y > 0) { const a = id, b = get(1, 0, 0), c = get(0, 1, 0), d = get(1, 1, 0); quad(tri, a, b, d, c, (mask & 1) !== 0); }
    }
    const t = prev; prev = cur; cur = t;
  }
  void R;
  return { pos: new Float32Array(pos), col: new Uint8Array(col), idx: new Uint32Array(tri) };
}
function quad(tri, a, b, c, d, flip) { if (a < 0 || b < 0 || c < 0 || d < 0) return; if (flip) tri.push(a, b, c, a, c, d); else tri.push(a, c, b, a, d, c); }
/* ---------- checks on the finished mesh ---------- */
function analyse(m) {
  const P = m.pos, I = m.idx, nT = I.length / 3, nV = P.length / 3; let vol = 0, area = 0;
  const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (let i = 0; i < nV; i++) for (let k = 0; k < 3; k++) { const q = P[i * 3 + k]; if (q < lo[k]) lo[k] = q; if (q > hi[k]) hi[k] = q; }
  const edge = new Map(), par = new Int32Array(nV).map((_, i) => i), find = x => { while (par[x] !== x) { par[x] = par[par[x]]; x = par[x]; } return x; };
  for (let t = 0; t < nT; t++) {
    const a = I[t * 3], b = I[t * 3 + 1], c = I[t * 3 + 2];
    const ax = P[a * 3], ay = P[a * 3 + 1], az = P[a * 3 + 2], bx = P[b * 3], by = P[b * 3 + 1], bz = P[b * 3 + 2], cx = P[c * 3], cy = P[c * 3 + 1], cz = P[c * 3 + 2];
    vol += (ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)) / 6;
    const ux = bx - ax, uy = by - ay, uz = bz - az, vx = cx - ax, vy = cy - ay, vz = cz - az; area += 0.5 * Math.hypot(uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx);
    for (const [p, q] of [[a, b], [b, c], [c, a]]) { const key = p < q ? p * nV + q : q * nV + p, e = edge.get(key); edge.set(key, e === undefined ? (p < q ? 1 : -1) : (e === 1 && p > q) || (e === -1 && p < q) ? 0 : 99); const ra = find(p), rb = find(q); if (ra !== rb) par[ra] = rb; }
  }
  let open = 0, bad = 0; for (const v of edge.values()) { if (v === 0) continue; if (v === 99) bad++; else open++; }
  const roots = new Set(); for (let i = 0; i < nV; i++) { if (par[i] === i || true) roots.add(find(i)); }
  const used = new Set(); for (let t = 0; t < I.length; t++) used.add(find(I[t]));
  return { vertices: nV, triangles: nT, volume: vol, area, bodies: used.size, openEdges: open, nonManifoldEdges: bad, watertight: open === 0 && bad === 0, lo, hi, size: [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]] };
}
/* keep only the largest connected body: anything smaller than the resolution that floated free (for example a support tip) is dropped */
function keepLargest(m) {
  const I = m.idx, nV = m.pos.length / 3, par = new Int32Array(nV).map((_, i) => i), find = x => { while (par[x] !== x) { par[x] = par[par[x]]; x = par[x]; } return x; };
  for (let t = 0; t < I.length; t += 3) { const a = find(I[t]), b = find(I[t + 1]), c = find(I[t + 2]); if (a !== b) par[a] = b; const b2 = find(I[t + 1]); if (b2 !== find(I[t + 2])) par[b2] = find(I[t + 2]); }
  const cnt = new Map(); for (let t = 0; t < I.length; t += 3) { const r = find(I[t]); cnt.set(r, (cnt.get(r) || 0) + 1); }
  if (cnt.size <= 1) return 0; let best = null, bc = -1; for (const [r, c] of cnt) if (c > bc) { bc = c; best = r; }
  const map = new Int32Array(nV).fill(-1), pos = [], col = [], idx = []; let removed = cnt.size - 1;
  for (let t = 0; t < I.length; t += 3) { if (find(I[t]) !== best) continue; for (let k = 0; k < 3; k++) { const v = I[t + k]; if (map[v] < 0) { map[v] = pos.length / 3; pos.push(m.pos[v * 3], m.pos[v * 3 + 1], m.pos[v * 3 + 2]); col.push(m.col[v * 3], m.col[v * 3 + 1], m.col[v * 3 + 2]); } idx.push(map[v]); } }
  m.pos = new Float32Array(pos); m.col = new Uint8Array(col); m.idx = new Uint32Array(idx); return removed;
}
/* ---------- build ---------- */
function build(L, opt) {
  opt = opt || {}; const q = opt.quality || 'standard', c = chooseCell(L, q, L.stickD), h = opt.cell || c.h, t0 = Date.now();
  const F = sdf(L, h, opt.fillet !== undefined ? opt.fillet : L.o.fillet);
  const colorOf = id => { if (id === 65535) return [170, 170, 175]; const a = L.atoms[id]; if (!a) return [170, 170, 175]; return [(a.col >> 16) & 255, (a.col >> 8) & 255, a.col & 255]; };
  const fixed = disambiguate(F), m = surfaceNets(F, colorOf), dropped = keepLargest(m), st = analyse(m); st.ambiguous = fixed; st.dropped = dropped;
  if (st.volume < 0) { for (let i = 0; i < m.idx.length; i += 3) { const t = m.idx[i + 1]; m.idx[i + 1] = m.idx[i + 2]; m.idx[i + 2] = t; } st.volume = -st.volume; }
  st.cell = h; st.coarse = h > (L.stickD || 2) / 3; st.stickCells = (L.stickD || 2) / h; st.ms = Date.now() - t0; st.grid = [F.nx, F.ny, F.nz];
  m.stats = st; return m;
}
function normals(m) { const P = m.pos, I = m.idx, N = new Float32Array(P.length); for (let t = 0; t < I.length; t += 3) { const a = I[t] * 3, b = I[t + 1] * 3, c = I[t + 2] * 3, ux = P[b] - P[a], uy = P[b + 1] - P[a + 1], uz = P[b + 2] - P[a + 2], vx = P[c] - P[a], vy = P[c + 1] - P[a + 1], vz = P[c + 2] - P[a + 2], nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx; for (const o of [a, b, c]) { N[o] += nx; N[o + 1] += ny; N[o + 2] += nz; } } for (let i = 0; i < N.length; i += 3) { const l = Math.hypot(N[i], N[i + 1], N[i + 2]) || 1; N[i] /= l; N[i + 1] /= l; N[i + 2] /= l; } return N; }
/* ---------- files ---------- */
function toSTL(m, name) {
  const nT = m.idx.length / 3, buf = new ArrayBuffer(84 + nT * 50), dv = new DataView(buf), P = m.pos, I = m.idx;
  const hd = ('CCX Print ' + (name || 'model') + ', units mm').slice(0, 79); for (let i = 0; i < hd.length; i++) dv.setUint8(i, hd.charCodeAt(i)); dv.setUint32(80, nT, true);
  let o = 84; for (let t = 0; t < nT; t++) { const a = I[t * 3] * 3, b = I[t * 3 + 1] * 3, c = I[t * 3 + 2] * 3, ux = P[b] - P[a], uy = P[b + 1] - P[a + 1], uz = P[b + 2] - P[a + 2], vx = P[c] - P[a], vy = P[c + 1] - P[a + 1], vz = P[c + 2] - P[a + 2]; let nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx; const l = Math.hypot(nx, ny, nz) || 1; nx /= l; ny /= l; nz /= l;
    dv.setFloat32(o, nx, true); dv.setFloat32(o + 4, ny, true); dv.setFloat32(o + 8, nz, true); o += 12; for (const q of [a, b, c]) { dv.setFloat32(o, P[q], true); dv.setFloat32(o + 4, P[q + 1], true); dv.setFloat32(o + 8, P[q + 2], true); o += 12; } dv.setUint16(o, 0, true); o += 2; }
  return buf;
}
function toPLY(m) {
  const nV = m.pos.length / 3, nT = m.idx.length / 3, head = 'ply\nformat binary_little_endian 1.0\ncomment CCX Print, units mm\nelement vertex ' + nV + '\nproperty float x\nproperty float y\nproperty float z\nproperty uchar red\nproperty uchar green\nproperty uchar blue\nelement face ' + nT + '\nproperty list uchar int vertex_indices\nend_header\n';
  const hb = new TextEncoder().encode(head), buf = new ArrayBuffer(hb.length + nV * 15 + nT * 13), u8 = new Uint8Array(buf), dv = new DataView(buf); u8.set(hb, 0); let o = hb.length;
  for (let i = 0; i < nV; i++) { dv.setFloat32(o, m.pos[i * 3], true); dv.setFloat32(o + 4, m.pos[i * 3 + 1], true); dv.setFloat32(o + 8, m.pos[i * 3 + 2], true); u8[o + 12] = m.col[i * 3]; u8[o + 13] = m.col[i * 3 + 1]; u8[o + 14] = m.col[i * 3 + 2]; o += 15; }
  for (let t = 0; t < nT; t++) { u8[o] = 3; dv.setInt32(o + 1, m.idx[t * 3], true); dv.setInt32(o + 5, m.idx[t * 3 + 1], true); dv.setInt32(o + 9, m.idx[t * 3 + 2], true); o += 13; }
  return buf;
}
return { QUALITY, keepLargest, build, sdf, surfaceNets, analyse, normals, toSTL, toPLY, chooseCell, primitives };
});
