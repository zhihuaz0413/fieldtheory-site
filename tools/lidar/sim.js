// The Python simulator's model, in the browser. tests/test_viewer.py checks that both agree.
const LidarSim = (() => {
  const T = 3.719, S90 = T + 1.2816, D = Math.PI / 180;

  function random(seed) {
    let a = seed >>> 0;
    const u = () => { a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
    return { u, n: () => Math.sqrt(-2 * Math.log(1 - u())) * Math.cos(2 * Math.PI * u()) };
  }

  function decode(b64) {
    const s = atob(b64), b = new Uint8Array(s.length);
    for (let i = 0; i < s.length; i++) b[i] = s.charCodeAt(i);
    return new Int16Array(b.buffer);
  }

  // Calls ray(azimuth, elevation, time) for one frame, keeping every `step`-th ray.
  function rays(p, data, frame, step, ray) {
    const T1 = 1 / p.hz;
    if (p.pattern === 'recorded') {
      const s = data.scans[p.table], total = s.length / 2;
      for (let i = 0; i < p.n; i += step) { const j = (i + frame * p.n) % total * 2; ray(s[j] / 100, s[j + 1] / 100, i / p.n * T1); }
      return;
    }
    if (p.pattern === 'two_axis') {
      const n = Math.round(p.n * 360 / p.hfov), mid = (p.vmax + p.vmin) / 2, amp = (p.vmax - p.vmin) / 2;
      for (let i = 0; i < n; i += step) {
        const t = i / n * T1, g = t + frame * T1, az = 180 - (360 * p.hz * g) % 360;
        if (Math.abs(az) <= p.hfov / 2) ray(az, mid + amp * Math.sin(2 * Math.PI * p.vhz * g), t);
      }
      return;
    }
    const spin = p.pattern === 'spinning' || p.pattern === 'planar', tab = p.table && data.beams[p.table];
    const k = Math.max(1, Math.round(step)), cols = Math.max(1, Math.floor(p.cols / k));
    for (let c = 0; c < cols; c++) {
      const az = p.hfov * (.5 - (spin ? c : c + .5) / cols);
      const t = p.pattern === 'flash' ? 0 : c / cols * T1 * (spin ? p.hfov / 360 : 1);
      for (let r = 0; r < p.rows; r++) {
        if (tab) ray(az + tab.az[r], tab.el[r], t);
        else if (spin) ray(az, p.rows > 1 ? p.vmax - (p.vmax - p.vmin) * r / (p.rows - 1) : p.vmax, t);
        else ray(az, p.vmax - (p.vmax - p.vmin) * (r + .5) / p.rows, t);
      }
    }
  }

  function rotation(rpy = [0, 0, 0]) {
    const [r, p, y] = rpy.map(v => v * D), cr = Math.cos(r), sr = Math.sin(r), cp = Math.cos(p), sp = Math.sin(p), cy = Math.cos(y), sy = Math.sin(y);
    return [cy * cp, cy * sp * sr - sy * cr, cy * sp * cr + sy * sr, sy * cp, sy * sp * sr + cy * cr, sy * sp * cr - cy * sr, -sp, cp * sr, cp * cr];
  }

  function objects(scene) {
    const make = (o, ego) => {
      const m = scene.materials[o.material], h = o.shape === 'box' ? o.size.map(v => v / 2) : o.shape === 'cylinder' ? [o.radius, o.radius, o.height / 2] : o.shape === 'sphere' ? [o.radius, o.radius, o.radius] : [0, 0, 0];
      return { name: o.name, cls: o.class, shape: o.shape, h, pos: o.pose?.xyz || [0, 0, 0], R: rotation(o.pose?.rpy_deg), v: ego ? scene.ego.velocity || [0, 0, 0] : o.velocity || [0, 0, 0], rho: m.reflectivity_905nm, tr: m.transmission || 0, ego, bound: Math.hypot(...h) };
    };
    return [...scene.objects.map(o => make(o, false)), ...scene.ego.body.map(o => make(o, true))];
  }

  let cosine = 0;
  function hit(o, x, y, z, a, b, c) { // ray relative to the object's centre
    const R = o.R, h = o.h;
    const px = R[0] * x + R[3] * y + R[6] * z, py = R[1] * x + R[4] * y + R[7] * z, pz = R[2] * x + R[5] * y + R[8] * z;
    const dx = R[0] * a + R[3] * b + R[6] * c, dy = R[1] * a + R[4] * b + R[7] * c, dz = R[2] * a + R[5] * b + R[8] * c;
    if (o.shape === 'plane') { const t = -pz / dz; cosine = Math.abs(dz); return t > 0 ? t : Infinity; }
    if (o.shape === 'box') {
      let lo = -Infinity, hi = Infinity, cl = 0, ch = 0;
      const q = [px, py, pz], d = [dx, dy, dz];
      for (let i = 0; i < 3; i++) {
        if (d[i] === 0) { if (Math.abs(q[i]) > h[i]) return Infinity; continue; }
        let u = (-h[i] - q[i]) / d[i], w = (h[i] - q[i]) / d[i];
        if (u > w) { const s = u; u = w; w = s; }
        if (u > lo) { lo = u; cl = Math.abs(d[i]); }
        if (w < hi) { hi = w; ch = Math.abs(d[i]); }
      }
      if (hi < lo || hi <= 0) return Infinity;
      cosine = lo < 0 ? ch : cl;
      return lo < 0 ? hi : lo;
    }
    if (o.shape === 'sphere') {
      const B = px * dx + py * dy + pz * dz, C = px * px + py * py + pz * pz - h[0] * h[0], q = B * B - C;
      if (q < 0) return Infinity;
      const s = Math.sqrt(q), t = -B - s > 0 ? -B - s : -B + s;
      cosine = Math.abs(B + t) / h[0];
      return t > 0 ? t : Infinity;
    }
    let best = Infinity;
    const A = dx * dx + dy * dy, B = px * dx + py * dy, q = B * B - A * (px * px + py * py - h[0] * h[0]);
    if (A > 1e-12 && q >= 0) for (const s of [-1, 1]) {
      const t = (-B + s * Math.sqrt(q)) / A;
      if (t > 0 && t < best && Math.abs(pz + t * dz) <= h[2]) { best = t; cosine = Math.abs((px + t * dx) * dx + (py + t * dy) * dy) / h[0]; }
    }
    if (dz) for (const e of [-h[2], h[2]]) {
      const t = (e - pz) / dz, u = px + t * dx, w = py + t * dy;
      if (t > 0 && t < best && u * u + w * w <= h[0] * h[0]) { best = t; cosine = Math.abs(dz); }
    }
    return best;
  }

  function attenuation(w, nm) { // ITU-R P.1814-1, one way, per metre
    let db = 0;
    if (w.rain) db += 1.2924 * w.rain ** .6436;
    if (w.vis) { const v = w.vis, q = v > 50 ? 1.6 : v > 6 ? 1.3 : v >= 1 ? .16 * v + .34 : Math.max(v - .5, 0); db += 17 / v * (.55 / (nm / 1000)) ** q; }
    return db / 4342.944819;
  }

  // 1-sigma range noise: a measured curve over signal if there is one, else the published value.
  function sigma(p, sig) {
    if (!p.curve) return p.sigma * Math.min(3, Math.max(1, Math.sqrt(4 * S90 / sig)));
    const x = Math.log(Math.max(sig / S90, 1e-9)), c = p.curve;
    let i = 1;
    while (i < c.length - 1 && Math.log(c[i][0]) < x) i++;
    const x0 = Math.log(c[i - 1][0]), f = Math.min(1, Math.max(0, (x - x0) / (Math.log(c[i][0]) - x0)));
    return Math.exp(Math.log(c[i - 1][1]) * (1 - f) + Math.log(c[i][1]) * f);
  }

  // Points come back in the vehicle frame: xyz triples, object index (-1 = false return) and distance.
  function run(model, scene, mount, weather, data, { frame = 0, frames = 1, maxRays = 4e5, noise = true } = {}) {
    const p = model.p, objs = objects(scene), M = scene.ego.mounts[mount], R = rotation(M.rpy_deg), O = M.xyz, V = scene.ego.velocity || [0, 0, 0];
    const step = Math.max(1, Math.ceil(p.n * frames / maxRays)), al = attenuation(weather, p.wl), tEnd = 1 / p.hz, G = random(frame + 1), speed = Math.hypot(...V);
    const near = objs.map(o => { const c = o.pos.map((v, i) => v - O[i]), d = Math.hypot(...c), s = o.bound + (Math.hypot(...o.v) + speed) * tEnd; return { o, c, s2: s * s, d2: d * d, all: o.shape === 'plane' || d <= s, far: o.shape !== 'plane' && d - s > p.rmax }; }).filter(q => !q.far);
    const ids = near.map(q => objs.indexOf(q.o)), xyz = [], idx = [], dist = [], counts = new Float64Array(objs.length);
    let shot = 0;
    for (let f = 0; f < frames; f++) rays(p, data, frame + f, step, (az, el, t) => {
      shot++;
      const e = el * D, z = az * D, ce = Math.cos(e), u = ce * Math.cos(z), v = ce * Math.sin(z), w = Math.sin(e);
      const a0 = R[0] * u + R[1] * v + R[2] * w, b0 = R[3] * u + R[4] * v + R[5] * w, c0 = R[6] * u + R[7] * v + R[8] * w;
      let a = a0, b = b0, c = c0;
      if (noise && p.jit) { // the beam wobbles; the reported direction does not show it
        a += G.n() * p.jit * D; b += G.n() * p.jit * D; c += G.n() * p.jit * D;
        const n = Math.hypot(a, b, c); a /= n; b /= n; c /= n;
      }
      let best = Infinity, k = -1, cs = 0;
      for (let i = 0; i < near.length; i++) {
        const q = near[i], o = q.o;
        if (!q.all) { const s = a * q.c[0] + b * q.c[1] + c * q.c[2]; if (s <= 0 || q.d2 - s * s > q.s2) continue; }
        if (o.tr && G.u() < o.tr) continue;
        const h = hit(o, O[0] + (V[0] - o.v[0]) * t - o.pos[0], O[1] + (V[1] - o.v[1]) * t - o.pos[1], O[2] + (V[2] - o.v[2]) * t - o.pos[2], a, b, c);
        if (h < best) { best = h; k = i; cs = cosine; }
      }
      let r = best, j = k < 0 ? -1 : ids[k], ok = k >= 0 && best >= p.rmin && best <= p.rmax && !near[k].o.ego, sig = 0;
      if (k >= 0) sig = S90 * near[k].o.rho * cs / p.rho * (p.r0 / Math.max(best, 1e-3)) ** (1 / p.k) * Math.exp(-2 * al * best);
      if (noise) {
        ok = ok && sig + G.n() > T;
        if (ok) r += G.n() * sigma(p, sig);
        if (weather.clutter && G.u() < weather.clutter) { const g = p.rmin - 3 * Math.log(1 - G.u()); if (g < Math.min(best, p.rmax)) { r = g; j = -1; ok = true; } }
        if (!ok && G.u() < 1e-4) { r = p.rmin + G.u() * (p.rmax - p.rmin); j = -1; ok = true; }
      }
      if (!ok) return;
      xyz.push(O[0] + a0 * r, O[1] + b0 * r, O[2] + c0 * r); idx.push(j); dist.push(r);
      if (j >= 0) counts[j]++;
    });
    return { xyz: new Float32Array(xyz), idx, dist, counts, objs, shot, step, scale: p.n * frames / shot, returns: idx.length };
  }
  return { run, decode, objects, rotation, sigma };
})();
if (typeof module !== 'undefined') module.exports = LidarSim;
