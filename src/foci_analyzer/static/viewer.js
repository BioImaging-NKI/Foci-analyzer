// The image viewer: WebGL2, tiles from a pyramid, channels composed in the shader.
// Layers are images (16-bit tiles, contrast and color applied in the shader, so they change without a
// request) and label images (drawn as outlines). Markers and the scale bar are drawn on a 2D canvas on top.

const TILE = 512, MAX_TILES = 320, MAX_REQUESTS = 6;
const INSET = 150, INSET_MARGIN = 10;  // the overview in the top right corner when zoomed in: its long side (CSS px)

const VS = `#version 300 es
in vec2 a; uniform vec4 rect; uniform vec4 uvr; out vec2 uv;
void main() { uv = uvr.xy + a * uvr.zw; gl_Position = vec4(rect.xy + a * rect.zw, 0.0, 1.0); }`;
const FS_IMAGE = `#version 300 es
precision highp float; precision highp usampler2D;
uniform usampler2D tex; uniform vec2 range; uniform vec3 color; in vec2 uv; out vec4 o;
void main() {
  float v = float(texture(tex, uv).r);
  o = vec4(color * clamp((v - range.x) / max(range.y - range.x, 1.0), 0.0, 1.0), 1.0);
}`;
const FS_LABELS = `#version 300 es
precision highp float; precision highp usampler2D;
uniform usampler2D tex; uniform vec2 d; uniform vec4 color; uniform float fill; uniform float even; in vec2 uv; out vec4 o;
void main() {
  uint c = texture(tex, uv).r;
  if (c == 0u) discard;
  bool edge = texture(tex, uv + vec2(d.x, 0.0)).r != c || texture(tex, uv - vec2(d.x, 0.0)).r != c
           || texture(tex, uv + vec2(0.0, d.y)).r != c || texture(tex, uv - vec2(0.0, d.y)).r != c;
  if (!edge && fill <= 0.0) discard;
  // the inside lightly filled, the outline solid; even: all of it lightly filled, without an outline
  o = edge && even < 0.5 ? color : vec4(color.rgb, color.a * fill);
}`;

// the color of a track: as the cells of that track are filled with "Color cells by: track" (the shader below)
export function trackColor(v) {
  const fr = (a) => a - Math.floor(a), h = fr(v * 0.618034), sat = 0.55 + 0.4 * fr(v * 0.37), val = 0.75 + 0.25 * fr(v * 0.71);
  const k = (n) => { const q = Math.min(Math.max(Math.abs(((h * 6 + n) % 6) - 3) - 1, 0), 1); return Math.round(255 * val * (1 - sat + sat * q)); };
  return `rgb(${k(0)},${k(4)},${k(2)})`;
}
// cells colored by a measure: values 1..65535 through a color map (dark blue, teal, yellow), stretched
// between `vrange` (0..1 of the values); or, with `cat`, every label its own color (neighbors differ)
const FS_VALUE = `#version 300 es
precision highp float; precision highp usampler2D;
uniform usampler2D tex; uniform float alpha; uniform vec2 vrange; uniform float cat; in vec2 uv; out vec4 o;
vec3 hsv(float h, float s, float v) { vec3 k = clamp(abs(mod(h * 6.0 + vec3(0.0, 4.0, 2.0), 6.0) - 3.0) - 1.0, 0.0, 1.0); return v * mix(vec3(1.0), k, s); }
void main() {
  uint v = texture(tex, uv).r;
  if (v == 0u) discard;
  if (cat > 0.0) {
    float f = float(v);
    o = vec4(hsv(fract(f * 0.618034), 0.55 + 0.4 * fract(f * 0.37), 0.75 + 0.25 * fract(f * 0.71)), alpha);
    return;
  }
  float t = clamp((float(v - 1u) / 65534.0 - vrange.x) / max(vrange.y - vrange.x, 1e-6), 0.0, 1.0);
  vec3 a = vec3(0.23, 0.10, 0.55), b = vec3(0.13, 0.62, 0.55), c = vec3(0.99, 0.91, 0.14);
  o = vec4(t < 0.5 ? mix(a, b, t * 2.0) : mix(b, c, t * 2.0 - 1.0), alpha);
}`;

// outlines as polygons from the server (/api/contours): float32 [label, n, x1, y1, ..., xn, yn] per object
export function parsePolys(buffer) {
  const f = new Float32Array(buffer), out = [];
  for (let k = 0; k + 1 < f.length;) {
    const id = f[k], n = f[k + 1], pts = f.subarray(k + 2, k + 2 + 2 * n);
    let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity, sx = 0, sy = 0;
    for (let i = 0; i < pts.length; i += 2) {
      const x = pts[i], y = pts[i + 1];
      if (x < x0) x0 = x; if (x > x1) x1 = x; if (y < y0) y0 = y; if (y > y1) y1 = y; sx += x; sy += y;
    }
    out.push({ id, pts, bb: [x0, y0, x1, y1], cx: sx / n, cy: sy / n });
    k += 2 + 2 * n;
  }
  return out;
}
// whether (x, y) lies inside a polygon (even-odd rule)
export function inside(poly, x, y) {
  const p = poly.pts, n = p.length / 2; let c = false;
  if (x < poly.bb[0] || x > poly.bb[2] || y < poly.bb[1] || y > poly.bb[3]) return false;
  for (let i = 0, j = n - 1; i < n; j = i++) {
    const xi = p[2 * i], yi = p[2 * i + 1], xj = p[2 * j], yj = p[2 * j + 1];
    if ((yi > y) !== (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) c = !c;
  }
  return c;
}

function program(gl, fs) {
  const p = gl.createProgram();
  for (const [type, src] of [[gl.VERTEX_SHADER, VS], [gl.FRAGMENT_SHADER, fs]]) {
    const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
    gl.attachShader(p, s);
  }
  gl.bindAttribLocation(p, 0, "a"); gl.linkProgram(p);
  const u = {};
  for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS); i++) {
    const name = gl.getActiveUniform(p, i).name; u[name] = gl.getUniformLocation(p, name);
  }
  return { p, u };
}

export class Viewer {
  // fetchTile(url) → Promise<Response> with the headers X-Width and X-Height and 16-bit pixels as body
  constructor(canvas, top, fetchTile) {
    this.canvas = canvas; this.top = top; this.fetchTile = fetchTile;
    this.W = 0; this.H = 0; this.view = { s: 1, tx: 0, ty: 0 };
    this.rings = false; this.ringSize = 1; this.colocRings = true; this.opacity = 1;  // of the overlays, not of the selected and removed cells
    this.layers = []; this.markers = []; this.shapes = []; this.numbers = null; this.zslice = null; this.box = null; this.pixelSize = null; this.unit = "µm";
    this.onclick = null; this.onview = null;
    this.tiles = new Map(); this.queue = []; this.busy = 0; this.wanted = new Set(); this.frame = 0; this.dirty = false;
    this.prefetch = null; this.range = null; this.unfetchable = new Set();  // see _ahead
    this.gl = canvas.getContext("webgl2", { alpha: false, antialias: false });
    if (!this.gl) throw new Error("this browser has no WebGL2");
    this._setupGL(); this._watchGL(canvas);
    this._events();
    new ResizeObserver(() => this.draw()).observe(canvas.parentElement);
  }

  // ---- the WebGL context. A browser allows a page about 16 of them and takes the oldest away when there are more
  // (the graphs of the Results page use them too): the viewer then went blank. A lost context is restored (or, when
  // the browser does not restore it, replaced by a new canvas), and the tiles are loaded again.
  _setupGL() {
    const gl = this.gl;
    this.pImage = program(gl, FS_IMAGE); this.pLabels = program(gl, FS_LABELS); this.pValue = program(gl, FS_VALUE);
    const buf = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, buf);
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([0, 0, 1, 0, 0, 1, 1, 1]), gl.STATIC_DRAW);
    gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
    gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1); gl.enable(gl.BLEND);
  }
  _watchGL(canvas) {
    canvas.addEventListener("webglcontextlost", (e) => {
      e.preventDefault();  // asks the browser to restore it
      this.lostAt = performance.now(); this.tiles.clear(); this.queue = [];
    });
    canvas.addEventListener("webglcontextrestored", () => {
      if (canvas !== this.canvas) return;
      this._setupGL(); this.lostAt = 0; this.tiles.clear(); this.requestDraw();
    });
  }
  _newCanvas() {
    const c = this.canvas.cloneNode(false);
    this.canvas.replaceWith(c); this.canvas = c;
    this.gl = c.getContext("webgl2", { alpha: false, antialias: false });
    if (!this.gl) return false;
    this._setupGL(); this._watchGL(c); this.lostAt = 0; this.tiles.clear(); this.queue = [];
    return true;
  }

  setImage(width, height) { this.W = width; this.H = height; this.maxLevel = Math.min(8, Math.max(0, Math.ceil(Math.log2(Math.max(width, height) / TILE)))); }
  requestDraw() {
    if (this.dirty) return;
    this.dirty = true;
    const go = () => { if (this.dirty) { this.dirty = false; this.draw(); } };
    requestAnimationFrame(go); setTimeout(go, 150);  // the timer: a browser may hold back animation frames
  }

  // ---- view
  size() { const r = this.canvas.parentElement.getBoundingClientRect(); return [r.width, r.height]; }
  fit() {
    if (!this.W) return;
    const [w, h] = this.size(), s = Math.min(w / this.W, h / this.H);
    this.view = { s, tx: (w - this.W * s) / 2, ty: (h - this.H * s) / 2 }; this.requestDraw();
  }
  centerOn(x, y, widthPx) {  // show `widthPx` image pixels around (x, y)
    const [w, h] = this.size(), s = Math.min(40, Math.min(w, h) / widthPx);
    this.view = { s, tx: w / 2 - x * s, ty: h / 2 - y * s }; this.requestDraw();
  }
  zoom() { return this.view.s * (window.devicePixelRatio || 1); }  // 1: one image pixel on one screen pixel
  zoomTo(z) {  // around the center of the view
    if (!this.W) return;
    const [w, h] = this.size(), now = this.glide ? this.glide.s : this.view.s;
    this.zoomAt(w / 2, h / 2, z / (window.devicePixelRatio || 1) / now);
  }
  zoomAt(px, py, factor) {  // glides to its target around the cursor, so a wheel notch does not jump
    if (!this.W) return;
    const [w, h] = this.size(), smin = Math.min(w / this.W, h / this.H) / 2;
    const target = Math.min(40, Math.max(smin, (this.glide ? this.glide.s : this.view.s) * factor));
    const start = !this.glide; this.glide = { s: target, px, py, t: null };
    if (start) requestAnimationFrame((now) => this._glide(now));
  }
  _glide(now) {
    const g = this.glide; if (!g) return;
    const dt = g.t === null ? 16 : Math.max(0, now - g.t); g.t = now;  // never a negative step: that zooms the wrong way
    const v = this.view; let s = v.s * Math.pow(g.s / v.s, 1 - Math.exp(-dt / 35));
    const done = Math.abs(Math.log(g.s / s)) < 0.002; if (done) s = g.s;
    const ix = (g.px - v.tx) / v.s, iy = (g.py - v.ty) / v.s;
    this.view = { s, tx: g.px - ix * s, ty: g.py - iy * s }; this.draw();
    if (done) this.glide = null; else requestAnimationFrame((t) => this._glide(t));
  }
  _events() {
    const top = this.top; let drag = null;
    top.addEventListener("wheel", (e) => {
      e.preventDefault(); const r = top.getBoundingClientRect();
      // Ctrl + wheel: Z, Alt + wheel: T (one step per notch; a touchpad's small steps add up)
      if ((e.ctrlKey || e.altKey) && this.onstep) {
        const axis = e.ctrlKey ? "z" : "t", d = e.deltaY || e.deltaX;
        if (this._stepAxis !== axis) { this._stepAxis = axis; this._stepSum = 0; }
        this._stepSum += Math.abs(d) >= 50 ? Math.sign(d) * 50 : d;
        while (Math.abs(this._stepSum) >= 50) { const s = Math.sign(this._stepSum); this._stepSum -= s * 50; this.onstep(axis, s); }
        return;
      }
      this.zoomAt(e.clientX - r.left, e.clientY - r.top, Math.pow(1.33, -e.deltaY / 100));
    }, { passive: false });
    const at = (e) => { const r = top.getBoundingClientRect(); return [(e.clientX - r.left - this.view.tx) / this.view.s, (e.clientY - r.top - this.view.ty) / this.view.s]; };
    const local = (e) => { const r = top.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
    top.addEventListener("pointerdown", (e) => {
      const p = this._insetAt(...local(e));
      if (p) { drag = { inset: true }; top.setPointerCapture(e.pointerId); this._centerAt(...p); return; }  // the overview: go there
      // Shift + drag: a box that selects the cells in it (instead of moving the image)
      drag = { x: e.clientX, y: e.clientY, moved: 0, box: e.shiftKey && this.onbox ? at(e) : null };
      top.setPointerCapture(e.pointerId); if (!drag.box) top.classList.add("dragging");
    });
    top.addEventListener("pointermove", (e) => {
      if (!drag) { top.classList.toggle("on-inset", !!this._insetAt(...local(e))); return; }
      if (drag.inset) { const r = this.insetRect; if (r) { const [px, py] = local(e); this._centerAt(Math.min(this.W, Math.max(0, (px - r.x) / r.k)), Math.min(this.H, Math.max(0, (py - r.y) / r.k))); } return; }
      if (drag.box) { drag.moved += Math.abs(e.clientX - drag.x) + Math.abs(e.clientY - drag.y); drag.x = e.clientX; drag.y = e.clientY; this.selBox = [...drag.box, ...at(e)]; this.requestDraw(); return; }
      const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
      drag.moved += Math.abs(dx) + Math.abs(dy); drag.x = e.clientX; drag.y = e.clientY;
      this.view.tx += dx; this.view.ty += dy; this.requestDraw();
    });
    top.addEventListener("pointerup", (e) => {
      top.classList.remove("dragging");
      if (drag && drag.inset) { drag = null; return; }
      if (drag && drag.box && drag.moved >= 4 && this.selBox) {
        const [x0, y0, x1, y1] = this.selBox; this.selBox = null; this.requestDraw();
        this.onbox(Math.min(x0, x1), Math.min(y0, y1), Math.max(x0, x1), Math.max(y0, y1));
      } else if (drag && drag.moved < 4 && this.onclick && this.W) {
        this.selBox = null; this.onclick(...at(e), e);
      }
      drag = null;
    });
  }

  // ---- tiles
  _tile(layer, key, L, tx, ty) {
    const id = `${key}|${L}|${tx}|${ty}`; this.wanted.add(id);
    let t = this.tiles.get(id);
    if (!t && layer) {
      this._dropAhead();  // what is on screen goes first
      t = { ready: false, used: this.frame }; this.tiles.set(id, t); this.queue.push({ id, layer, L, tx, ty }); this._pump();
    }
    if (t) t.used = this.frame;
    return t && t.ready ? t : null;
  }
  _pump() {
    while (this.busy < MAX_REQUESTS && this.queue.length) {
      const job = this.queue.pop();  // newest first: what is on screen now
      if (!job.ahead && !this.wanted.has(job.id)) { this.tiles.delete(job.id); continue; }
      this.busy++;
      this.fetchTile(job.layer.url(job.L, job.tx * TILE, job.ty * TILE, TILE, TILE)).then(async (r) => {
        const w = +r.headers.get("X-Width"), h = +r.headers.get("X-Height"), data = new Uint16Array(await r.arrayBuffer());
        const gl = this.gl, t = this.tiles.get(job.id);
        if (!t || gl.isContextLost()) return;
        const tex = gl.createTexture();
        gl.bindTexture(gl.TEXTURE_2D, tex);
        gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16UI, w, h, 0, gl.RED_INTEGER, gl.UNSIGNED_SHORT, data);
        for (const p of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, p, gl.NEAREST);
        for (const p of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, p, gl.CLAMP_TO_EDGE);
        Object.assign(t, { tex, w, h, ready: true }); this.requestDraw();
      }).catch(() => { this.tiles.delete(job.id); if (job.ahead) this.unfetchable.add(job.id); })
        .finally(() => { this.busy--; this._pump(); });
    }
    if (!this.busy && !this.queue.length) this._ahead();
  }
  // When nothing else is loading: the tiles of the planes `prefetch()` gives (the slices next to the one shown,
  // nearest first), at the level and place on screen, one plane at a time.
  _ahead() {
    const r = this.range;
    if (!r || !this.prefetch) return;
    for (const layers of this.prefetch()) {
      const jobs = new Map();
      for (const layer of layers) {
        if (!layer.on || (layer.minZoom && this.zoom() < layer.minZoom)) continue;
        const want = [[this.maxLevel, 0, 0]];
        for (let ty = r.y0; ty <= r.y1; ty++) for (let tx = r.x0; tx <= r.x1; tx++) want.push([r.L, tx, ty]);
        for (const [L, tx, ty] of want) {
          const id = `${layer.key}|${L}|${tx}|${ty}`;
          if (!this.tiles.has(id) && !this.unfetchable.has(id)) jobs.set(id, { id, layer, L, tx, ty, ahead: true });
        }
      }
      if (!jobs.size) continue;
      for (const id of jobs.keys()) this.tiles.set(id, { ready: false, used: this.frame });
      this.queue.push(...[...jobs.values()].reverse());  // taken from the end
      this._pump();
      return;
    }
  }
  _dropAhead() {
    if (!this.queue.some((j) => j.ahead)) return;
    for (const j of this.queue) if (j.ahead) this.tiles.delete(j.id);
    this.queue = this.queue.filter((j) => !j.ahead);
  }
  _trim() {
    if (this.tiles.size <= MAX_TILES) return;
    const old = [...this.tiles].filter(([, t]) => t.used < this.frame && t.ready).sort((a, b) => a[1].used - b[1].used);
    for (const [id, t] of old.slice(0, this.tiles.size - MAX_TILES)) { this.gl.deleteTexture(t.tex); this.tiles.delete(id); }
  }

  // ---- drawing
  draw() {
    if (this.gl.isContextLost()) {  // wait a moment for the browser to restore it, else start over on a new canvas
      if (!this.lostAt) this.lostAt = performance.now();
      if (performance.now() - this.lostAt < 1000 || !this._newCanvas()) { setTimeout(() => this.requestDraw(), 250); return; }
    }
    const gl = this.gl, dpr = window.devicePixelRatio || 1, [cw, ch] = this.size();
    // an image opened while the viewer was hidden (zero size) got zoom 0: fit it once it can be seen
    if (this.W && cw > 0 && ch > 0 && !(this.view.s > 0)) { this.fit(); return; }
    const W =Math.max(1, Math.round(cw * dpr)), H = Math.max(1, Math.round(ch * dpr));
    for (const c of [this.canvas, this.top]) if (c.width !== W || c.height !== H) { c.width = W; c.height = H; }
    gl.viewport(0, 0, W, H); gl.clearColor(0.043, 0.051, 0.071, 1); gl.clear(gl.COLOR_BUFFER_BIT);
    this.frame++; this.wanted = new Set(); this.insetRect = null;
    if (this.W) {
      const { s, tx, ty } = this.view;
      const L = Math.min(this.maxLevel, Math.max(0, Math.floor(Math.log2(1 / (s * dpr)))));
      const f = 1 << L, lw = Math.ceil(this.W / f), lh = Math.ceil(this.H / f);
      const x0 = Math.max(0, Math.floor(-tx / s / f / TILE)), y0 = Math.max(0, Math.floor(-ty / s / f / TILE));
      const x1 = Math.min(Math.ceil(lw / TILE) - 1, Math.floor((cw - tx) / s / f / TILE));
      const y1 = Math.min(Math.ceil(lh / TILE) - 1, Math.floor((ch - ty) / s / f / TILE));
      this.range = { L, x0, y0, x1, y1 };
      for (const layer of this.layers) {
        if (!layer.on || (layer.minZoom && this.zoom() < layer.minZoom)) continue;  // minZoom: only when zoomed in
        const image = layer.type === "image", value = layer.type === "value", pr = image ? this.pImage : value ? this.pValue : this.pLabels;
        gl.useProgram(pr.p); gl.uniform1i(pr.u.tex, 0);
        if (image) { gl.blendFunc(gl.ONE, gl.ONE); gl.uniform2f(pr.u.range, layer.lo, layer.hi); gl.uniform3fv(pr.u.color, layer.color); }
        else if (value) {
          gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); gl.uniform1f(pr.u.alpha, layer.alpha ?? 0.6);
          gl.uniform2fv(pr.u.vrange, layer.range || [0, 1]); gl.uniform1f(pr.u.cat, layer.cat ? 1 : 0);
        }
        else { gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); const c = layer.color; gl.uniform4f(pr.u.color, c[0], c[1], c[2], c[3] * this.opacity); gl.uniform1f(pr.u.fill, layer.fill || 0); gl.uniform1f(pr.u.even, layer.even ? 1 : 0); }
        this._tile(layer, layer.key, this.maxLevel, 0, 0);  // the coarsest level is always kept as a stand-in
        for (let ty_ = y0; ty_ <= y1; ty_++) for (let tx_ = x0; tx_ <= x1; tx_++) {
          const tw = Math.min(TILE, lw - tx_ * TILE), th = Math.min(TILE, lh - ty_ * TILE);
          let t = this._tile(layer, layer.key, L, tx_, ty_), uv = [0, 0, 1, 1], texel = f;
          if (!t && layer.prevKey) t = this._tile(null, layer.prevKey, L, tx_, ty_);  // the previous result until the new one is there
          for (let l = L + 1; !t && l <= this.maxLevel; l++) {  // or a coarser tile that is loaded
            const k = 1 << (l - L), ax = Math.floor(tx_ / k), ay = Math.floor(ty_ / k);
            for (const key of [layer.key, layer.prevKey]) {
              const a = key && this._tile(null, key, l, ax, ay);
              if (a) { t = a; texel = f * k; uv = [(tx_ * TILE / k - ax * TILE) / a.w, (ty_ * TILE / k - ay * TILE) / a.h, tw / k / a.w, th / k / a.h]; break; }
            }
          }
          if (!t) continue;
          const ix = tx_ * TILE * f, iy = ty_ * TILE * f, iw = Math.min(tw * f, this.W - ix), ih = Math.min(th * f, this.H - iy);
          gl.uniform4f(pr.u.rect, (tx + ix * s) / cw * 2 - 1, 1 - (ty + iy * s) / ch * 2, iw * s / cw * 2, -ih * s / ch * 2);
          gl.uniform4f(pr.u.uvr, ...uv);
          if (!image && !value) { const px = Math.min((layer.width || 1) * 1.5 / (texel * s * dpr), 1); /* a thin line inside the edge pixel when zoomed in */ gl.uniform2f(pr.u.d, px / t.w, px / t.h); }
          gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, t.tex); gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4);
        }
      }
      this._inset(gl, dpr, cw, ch);
    }
    this._trim(); this._top(dpr, cw, ch);
    if (this.onview) this.onview();
  }
  // The overview: the whole image, small, in the top right corner, while part of it is outside the view; drawn
  // from the coarsest tile of every image layer (always loaded). _top dims it outside the visible part.
  _inset(gl, dpr, cw, ch) {
    const { s, tx, ty } = this.view, f = 1 << this.maxLevel;
    const outside = tx < -0.5 || ty < -0.5 || tx + this.W * s > cw + 0.5 || ty + this.H * s > ch + 0.5;
    if (!outside || this.noInset || cw < 320 || ch < 240 || Math.ceil(this.W / f) > TILE || Math.ceil(this.H / f) > TILE) return;
    const k = INSET / Math.max(this.W, this.H), w = this.W * k, h = this.H * k, x = cw - w - INSET_MARGIN, y = INSET_MARGIN;
    this.insetRect = { x, y, w, h, k };
    gl.enable(gl.SCISSOR_TEST);
    gl.scissor(Math.floor(x * dpr), Math.floor((ch - y - h) * dpr), Math.ceil(w * dpr), Math.ceil(h * dpr));
    gl.clearColor(0.043, 0.051, 0.071, 1); gl.clear(gl.COLOR_BUFFER_BIT); gl.disable(gl.SCISSOR_TEST);
    const pr = this.pImage;
    gl.useProgram(pr.p); gl.uniform1i(pr.u.tex, 0); gl.blendFunc(gl.ONE, gl.ONE);
    gl.uniform4f(pr.u.rect, x / cw * 2 - 1, 1 - y / ch * 2, w / cw * 2, -h / ch * 2); gl.uniform4f(pr.u.uvr, 0, 0, 1, 1);
    for (const layer of this.layers) {
      if (!layer.on || layer.type !== "image") continue;
      const t = this._tile(null, layer.key, this.maxLevel, 0, 0) || (layer.prevKey && this._tile(null, layer.prevKey, this.maxLevel, 0, 0));
      if (!t) continue;
      gl.uniform2f(pr.u.range, layer.lo, layer.hi); gl.uniform3fv(pr.u.color, layer.color);
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, t.tex); gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4);
    }
  }
  _insetAt(px, py) {  // the image point under (px, py) in the overview, or null
    const r = this.insetRect;
    if (!r || px < r.x - 2 || py < r.y - 2 || px > r.x + r.w + 2 || py > r.y + r.h + 2) return null;
    return [Math.min(this.W, Math.max(0, (px - r.x) / r.k)), Math.min(this.H, Math.max(0, (py - r.y) / r.k))];
  }
  _centerAt(x, y) { const [w, h] = this.size(), s = this.view.s; this.glide = null; this.view = { s, tx: w / 2 - x * s, ty: h / 2 - y * s }; this.requestDraw(); }
  // a PNG of what the viewer shows: the image layers and the markers and scale bar on top (not the overview)
  snapshot() {
    this.noInset = true; this.draw(); this.noInset = false; this.requestDraw();  // the WebGL picture is only readable in the same task as it was drawn
    const out = document.createElement("canvas");
    out.width = this.canvas.width; out.height = this.canvas.height;
    const ctx = out.getContext("2d");
    ctx.drawImage(this.canvas, 0, 0); ctx.drawImage(this.top, 0, 0);
    return out.toDataURL("image/png");
  }
  // all outlines of a set as one path in image pixels, for a zoom level: points closer together than about half a
  // screen pixel are left out, and outlines smaller than 2 screen pixels too (the markers still show those foci)
  _overview(polys, s) {
    const lod = Math.round(Math.log2(s) * 2) / 2, k = Math.pow(2, lod);
    this._paths = this._paths || new WeakMap();
    const have = this._paths.get(polys);
    if (have && have.lod === lod) return have.path;
    const path = new Path2D(), tol = 0.5 / k;
    for (const poly of polys) {
      const b = poly.bb, p = poly.pts;
      if (Math.max(b[2] - b[0], b[3] - b[1]) * k < 2) continue;
      let lx = p[0], ly = p[1]; path.moveTo(lx, ly);
      for (let i = 2; i < p.length; i += 2) {
        if (Math.abs(p[i] - lx) < tol && Math.abs(p[i + 1] - ly) < tol && i < p.length - 2) continue;
        lx = p[i]; ly = p[i + 1]; path.lineTo(lx, ly);
      }
      path.closePath();
    }
    this._paths.set(polys, { lod, path });
    return path;
  }
  // the tracks of a time-lapse: per track the centers over time, from `back` frames before the frame shown (the
  // trailing tail) to `ahead` frames after it (the leading tail, fainter; Infinity: the whole track), a dot at the
  // frame shown, a dashed line from a dividing cell to its daughter
  _tracks(ctx, tx, ty, s) {
    const tk = this.tracks;
    if (!tk || !tk.on || !tk.list) return;
    const byId = new Map(tk.list.map((tr) => [tr.id, tr])), from = tk.t - tk.back, to = tk.t + tk.ahead;
    const X = (x) => tx + tk.px(x) * s, Y = (y) => ty + tk.py(y) * s;
    ctx.lineJoin = "round"; ctx.lineCap = "round";
    for (const tr of tk.list) {
      const f = tr.f;
      if (f[0] > to || f.at(-1) < from) continue;
      const col = trackColor(tr.id), w = tr.id === tk.sel ? 2.2 : 1;  // the track of the selected cell: wider
      for (const [future, width] of [[true, w], [false, 1.6 * w]]) {  // the leading tail first, under the trailing one
        ctx.beginPath(); let moved = false;
        for (let i = 0; i < f.length; i++) {
          if (future ? f[i] < tk.t || f[i] > to : f[i] < from || f[i] > tk.t) continue;
          const x = X(tr.x[i]), y = Y(tr.y[i]);
          if (moved) ctx.lineTo(x, y); else { ctx.moveTo(x, y); moved = true; }
        }
        if (!moved) continue;
        ctx.globalAlpha = future ? 0.45 : 1;
        ctx.strokeStyle = "rgba(0,0,0,.6)"; ctx.lineWidth = width + 1.6; ctx.stroke();
        ctx.strokeStyle = col; ctx.lineWidth = width; ctx.stroke();
      }
      const parent = tr.parent && byId.get(tr.parent);  // the division: from the mother just before to the daughter
      if (parent && f[0] <= to && f[0] >= from) {
        const j = parent.f.lastIndexOf(f[0] - 1) >= 0 ? parent.f.lastIndexOf(f[0] - 1) : parent.f.findLastIndex((q) => q < f[0]);
        if (j >= 0) {
          ctx.globalAlpha = f[0] > tk.t ? 0.45 : 1;
          ctx.setLineDash([3, 3]); ctx.strokeStyle = col; ctx.lineWidth = 1.2;
          ctx.beginPath(); ctx.moveTo(X(parent.x[j]), Y(parent.y[j])); ctx.lineTo(X(tr.x[0]), Y(tr.y[0])); ctx.stroke(); ctx.setLineDash([]);
        }
      }
      ctx.globalAlpha = 1;
      const now = f.indexOf(tk.t);
      if (now >= 0) {
        ctx.beginPath(); ctx.arc(X(tr.x[now]), Y(tr.y[now]), 2.6, 0, 6.2832);
        ctx.fillStyle = col; ctx.fill(); ctx.strokeStyle = "#000"; ctx.lineWidth = 1; ctx.stroke();
      }
    }
    ctx.lineCap = "butt";
  }
  _top(dpr, cw, ch) {
    const screen = this.top.getContext("2d"); screen.setTransform(dpr, 0, 0, dpr, 0, 0); screen.clearRect(0, 0, cw, ch);
    if (!this.W) return;
    // overlays that are partly transparent are drawn on a canvas of their own first and put on the screen as a whole:
    // else the dark edges would show through the lines on top of them
    let ctx = screen;
    const soft = (on) => {
      if (this.opacity >= 1) return;
      if (on) {
        const c = this.softCanvas || (this.softCanvas = document.createElement("canvas"));
        if (c.width !== this.top.width || c.height !== this.top.height) { c.width = this.top.width; c.height = this.top.height; }
        ctx = c.getContext("2d"); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, cw, ch); ctx.lineJoin = "round";
      } else {
        screen.save(); screen.setTransform(1, 0, 0, 1, 0, 0); screen.globalAlpha = this.opacity;
        screen.drawImage(this.softCanvas, 0, 0); screen.restore(); ctx = screen;
      }
    };
    const { s, tx, ty } = this.view;
    // outlines as polygons (smooth outlines, the selected and the removed cells, the distance outside cells)
    const vx0 = -tx / s, vy0 = -ty / s, vx1 = (cw - tx) / s, vy1 = (ch - ty) / s;
    const trace = (path, poly) => {
      const p = poly.pts;
      path.moveTo(tx + p[0] * s, ty + p[1] * s);
      for (let i = 2; i < p.length; i += 2) path.lineTo(tx + p[i] * s, ty + p[i + 1] * s);
      path.closePath();
    };
    ctx.lineJoin = "round"; soft(true); let all = true;
    for (const sh of [...this.shapes.filter((q) => !q.only), ...this.shapes.filter((q) => q.only)]) {
      if (!sh.on || !sh.polys) continue;
      if (sh.only && all) { ctx.setLineDash([]); soft(false); all = false; }  // the selected and removed cells: as they are
      if (s <= 1 && !sh.only) {  // zoomed out: most outlines are in view; one path in image pixels, made once per zoom level
        const path = this._overview(sh.polys, s);
        ctx.setTransform(dpr * s, 0, 0, dpr * s, dpr * tx, dpr * ty);
        if (sh.fill) { ctx.fillStyle = sh.fill; ctx.fill(path, "evenodd"); }
        ctx.setLineDash((sh.dash || []).map((d) => d / s));
        if (sh.halo) { ctx.strokeStyle = "#000"; ctx.lineWidth = (sh.width + sh.halo) / s; ctx.stroke(path); }
        ctx.strokeStyle = sh.stroke; ctx.lineWidth = sh.width / s; ctx.stroke(path);
        ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
        continue;
      }
      const path = new Path2D(); let any = false;
      for (const poly of sh.polys) {
        const b = poly.bb;
        if (b[2] < vx0 || b[0] > vx1 || b[3] < vy0 || b[1] > vy1 || (sh.only && !sh.only.has(poly.id))) continue;
        trace(path, poly); any = true;
      }
      if (!any) continue;
      if (sh.fill) { ctx.fillStyle = sh.fill; ctx.fill(path, "evenodd"); }
      ctx.setLineDash(sh.dash || []);
      if (sh.halo) { ctx.strokeStyle = "#000"; ctx.lineWidth = sh.width + sh.halo; ctx.stroke(path); }
      ctx.strokeStyle = sh.stroke; ctx.lineWidth = sh.width; ctx.stroke(path);
    }
    ctx.setLineDash([]); if (all) soft(false);
    soft(true);
    this._tracks(ctx, tx, ty, s);  // under the numbers
    // the number of every cell that is large enough on the screen
    const nb = this.numbers;
    let fit = 0, small = 0;  // when a share of the numbers in view would not fit, none are shown (not a random few)
    if (nb && nb.on && nb.polys) for (const poly of nb.polys) {
      const b = poly.bb;
      if (b[2] < vx0 || b[0] > vx1 || b[3] < vy0 || b[1] > vy1) continue;
      if (Math.min(b[2] - b[0], b[3] - b[1]) * s < 16) small++; else fit++;
    }
    if (nb && nb.on && nb.polys && small <= 0.1 * (fit + small)) {
      ctx.font = "600 12px system-ui, sans-serif"; ctx.textAlign = "center"; ctx.textBaseline = "middle";
      ctx.lineWidth = 3; ctx.strokeStyle = "rgba(0,0,0,.85)";
      for (const poly of nb.polys) {
        const b = poly.bb;
        if (b[2] < vx0 || b[0] > vx1 || b[3] < vy0 || b[1] > vy1 || Math.min(b[2] - b[0], b[3] - b[1]) * s < 16) continue;
        const x = tx + poly.cx * s, y = ty + poly.cy * s, text = nb.text ? nb.text(poly.id) : String(poly.id);
        if (!text) continue;
        ctx.fillStyle = nb.removed && nb.removed.has(poly.id) ? "#ff6b6b" : "#fff";
        ctx.strokeText(text, x, y); ctx.fillText(text, x, y);
      }
      ctx.textAlign = "start"; ctx.textBaseline = "alphabetic";
    }
    // dots that shrink a little when zoomed out, so they do not cover the image; or rings around the foci
    const dot = Math.max(1, Math.min(2.6, 1.3 * Math.sqrt(s)));
    for (const m of this.markers) {
      if (!m.on || !m.pts) continue;
      const r = this.rings ? this.ringSize * Math.max(s < 0.5 ? 4 : 6, 1.5 * (m.size || 4) * s) : dot, gap = this.rings ? 4 : 1.3, far = r + 7;
      ctx.fillStyle = m.color; ctx.beginPath(); const rings = new Path2D();
      const p = m.pts, n = p.length / 6; let shown = 0;
      for (let i = 0; i < n; i++) {
        const o = i * 6;
        if (p[o + 3] < m.threshold) break;  // sorted from high to low
        if (this.zslice !== null && p[o + 2] >= 0 && Math.abs(p[o + 2] - this.zslice) > 1) continue;
        const x = tx + (p[o] + 0.5) * s, y = ty + (p[o + 1] + 0.5) * s;
        if (x < -far || y < -far || x > cw + far || y > ch + far) continue;
        if (++shown > 60000) break;
        ctx.moveTo(x + r, y); ctx.arc(x, y, r, 0, 6.2832);
        if (this.colocRings && p[o + 5] === 2 && s >= 1.5) { /* only when zoomed in: at a distance the rings would hide the image */ rings.moveTo(x + r + gap, y); rings.arc(x, y, r + gap, 0, 6.2832); }  // colocalizes
      }
      ctx.strokeStyle = "rgba(0,0,0,.7)"; ctx.lineWidth = this.rings ? 3.6 : 1.5; ctx.stroke();  /* a dark edge: the dots have the color of their channel */
      if (this.rings) { ctx.strokeStyle = m.color; ctx.lineWidth = 2; ctx.stroke(); } else ctx.fill();
      ctx.strokeStyle = "#000"; ctx.lineWidth = this.rings ? 3.4 : 2.4; ctx.stroke(rings); ctx.strokeStyle = "#fff"; ctx.lineWidth = this.rings ? 1.8 : 1; ctx.stroke(rings);
    }
    soft(false);
    if (this.box) {  // the analyzed part of a large image
      const [bx, by, bw, bh] = this.box;
      ctx.strokeStyle = "rgba(255,255,255,.7)"; ctx.lineWidth = 1; ctx.setLineDash([6, 4]);
      ctx.strokeRect(tx + bx * s, ty + by * s, bw * s, bh * s); ctx.setLineDash([]);
    }
    if (this.selBox) {  // the box being drawn with Shift + drag
      const [x0, y0, x1, y1] = this.selBox;
      ctx.fillStyle = "rgba(255,212,0,.12)"; ctx.strokeStyle = "#ffd400"; ctx.lineWidth = 1.2; ctx.setLineDash([5, 3]);
      ctx.fillRect(tx + Math.min(x0, x1) * s, ty + Math.min(y0, y1) * s, Math.abs(x1 - x0) * s, Math.abs(y1 - y0) * s);
      ctx.strokeRect(tx + Math.min(x0, x1) * s, ty + Math.min(y0, y1) * s, Math.abs(x1 - x0) * s, Math.abs(y1 - y0) * s); ctx.setLineDash([]);
    }
    const ir = this.insetRect;
    if (ir) {  // the overview: the visible part clear, the rest dimmed, a thin frame
      const x0 = Math.max(0, -tx / s), y0 = Math.max(0, -ty / s), x1 = Math.min(this.W, (cw - tx) / s), y1 = Math.min(this.H, (ch - ty) / s);
      const v = [ir.x + x0 * ir.k, ir.y + y0 * ir.k, Math.max(3, (x1 - x0) * ir.k), Math.max(3, (y1 - y0) * ir.k)];
      ctx.clearRect(ir.x - 2, ir.y - 2, ir.w + 4, ir.h + 4);  // no outlines or markers over it
      const dim = new Path2D(); dim.rect(ir.x, ir.y, ir.w, ir.h); dim.rect(...v);
      ctx.fillStyle = "rgba(0,0,0,.5)"; ctx.fill(dim, "evenodd");
      ctx.strokeStyle = "rgba(255,255,255,.45)"; ctx.lineWidth = 1; ctx.strokeRect(ir.x - 0.5, ir.y - 0.5, ir.w + 1, ir.h + 1);
      ctx.strokeStyle = "#fff"; ctx.lineWidth = 1.5; ctx.strokeRect(...v);
    }
    if (this.pixelSize) {  // scale bar
      const um = 110 / s * this.pixelSize, e = Math.pow(10, Math.floor(Math.log10(um)));
      const len = [5, 2, 1].map((k) => k * e).find((v) => v <= um) || e, px = len / this.pixelSize * s;
      ctx.fillStyle = "#fff"; ctx.fillRect(14, ch - 18, px, 3);
      ctx.font = "12px system-ui, sans-serif"; ctx.shadowColor = "#000"; ctx.shadowBlur = 3;
      ctx.fillText(`${len >= 1 ? len : len.toPrecision(1)} ${this.unit}`, 14, ch - 24); ctx.shadowBlur = 0;
    }
  }
}
