// Gaussian splatting of the quadrature that gives IIc. Every splat is one node of code/check_4d.py:
// position (K, u, v), width = size of the node's cell, opacity = column density of its contribution, colour = sign.
(function (ns) {
  "use strict";
  const VS = `precision highp float;
layout(location=0) in vec2 corner; layout(location=1) in vec3 pos; layout(location=2) in vec3 sig; layout(location=3) in float w;
uniform mat3 uView; uniform float uDist, uF, uGain; uniform vec2 uRes;
out vec2 vR; out float vTau; flat out float vSign;
void main() {
  vec3 c = uView * pos; c.z -= uDist; float z = -c.z, f = uF * uRes.y * .5;      // pixels
  mat3 S = uView * mat3(sig.x * sig.x, 0., 0., 0., sig.y * sig.y, 0., 0., 0., sig.z * sig.z) * transpose(uView);
  vec3 jx = vec3(f / z, 0., f * c.x / (z * z)), jy = vec3(0., f / z, f * c.y / (z * z));
  float a = dot(jx, S * jx) + .35, b = dot(jx, S * jy), d = dot(jy, S * jy) + .35; // projected covariance, plus half a pixel
  float m = .5 * (a + d), q = sqrt(max(.25 * (a - d) * (a - d) + b * b, 1e-9)), l1 = m + q, l2 = max(m - q, .05);
  vec2 e1 = abs(b) > 1e-6 ? normalize(vec2(l1 - d, b)) : (a >= d ? vec2(1., 0.) : vec2(0., 1.)), e2 = vec2(-e1.y, e1.x);
  vR = corner * 3.;
  vTau = uGain * abs(w) * (f * f / (z * z)) / (6.2831853 * sqrt(l1 * l2)); vSign = sign(w);
  vec2 px = e1 * vR.x * sqrt(l1) + e2 * vR.y * sqrt(l2) + vec2(f * c.x / z, f * c.y / z);
  gl_Position = vec4(px / (uRes * .5), 0., 1.);
}`;
  const FS = `precision highp float;
in vec2 vR; in float vTau; flat in float vSign; out vec4 frag; uniform vec3 uPos, uNeg;
void main() {
  float r = dot(vR, vR); if (r > 9.) discard;
  float a = 1. - exp(-vTau * exp(-.5 * r));
  frag = vec4((vSign > 0. ? uPos : uNeg) * a, a);
}`;
  const GAIN = 0.6;                                                // optical depth per unit of column density
  const BOX = [1.5, 1, 1];                                          // half sizes of the box: K, u, v

  ns.cloud = function (figure) {
    const D = window.CLOUD, canvas = figure.querySelector("canvas"), frame = figure.querySelector("svg.frame");
    const slider = figure.querySelector("input[type=range]"), play = figure.querySelector("[data-play]"), out = (n) => figure.querySelector(`[data-out=${n}]`);
    const curve = figure.querySelector("svg.curve"), lang = document.documentElement.lang;
    const fmt = (x, n) => (x < 0 ? "\u2212" : "") + Math.abs(x).toLocaleString(lang, { minimumFractionDigits: n, maximumFractionDigits: n });
    const nK = D.axes[0].length, value = D.running.map((e) => (e - 10) / 8);

    // ---- running value against K
    let W = 640; const H = 86, lo = -1.25, hi = -0.5, px = (x) => x * W, py = (y) => H - 6 - ((y - lo) / (hi - lo)) * (H - 12);
    const pts = [[0, lo], ...D.axes[0].map((x, i) => [x, value[i]]), [1, value[nK - 1]]];
    const path = (p) => "M" + p.map(([x, y]) => `${px(x).toFixed(1)} ${py(y).toFixed(1)}`).join("L");
    new ResizeObserver(() => {
      W = curve.clientWidth || 640; curve.setAttribute("viewBox", `0 0 ${W} ${H}`);
      curve.innerHTML = `<path class="target" d="M0 ${py(value[nK - 1])}H${W}"/><path class="rest" d="${path(pts)}"/><path class="done"/><circle r="4.5"/>`;
      readout(+slider.value / 1000);
    }).observe(curve);
    const at = (s) => { let i = 1; while (i < pts.length - 1 && pts[i][0] < s) i++; const [a, b] = [pts[i - 1], pts[i]], t = b[0] > a[0] ? Math.min(1, (s - a[0]) / (b[0] - a[0])) : 1; return a[1] + (b[1] - a[1]) * t; };
    function readout(s) {
      const v = s >= 1 ? value[nK - 1] : at(s), K = s / (1 - s);
      out("k").textContent = s >= 0.995 ? "\u221e" : K.toLocaleString(lang, { maximumFractionDigits: K < 10 ? 2 : 0 });
      out("e").textContent = fmt(v * 8 + 10, 4); out("v").textContent = fmt(v, s >= 1 ? 6 : 4);
      if (!curve.firstChild) return;
      curve.querySelector(".done").setAttribute("d", path([...pts.filter((p) => p[0] < s), [s, v]]));
      const c = curve.querySelector("circle"); c.setAttribute("cx", px(s)); c.setAttribute("cy", py(v));
      slider.setAttribute("aria-valuetext", `K = ${out("k").textContent}, IIc = ${out("v").textContent}`);
    }

    // ---- splats
    let gl, prog;
    const cam = { yaw: -0.55, pitch: 0.36, yawMin: -1.5, yawMax: 1.5, pitchMin: -0.3, pitchMax: 1.35 }, DIST = 5.4;
    let ask = () => {};
    try {
      gl = canvas.getContext("webgl2", { antialias: false, alpha: true, premultipliedAlpha: true, preserveDrawingBuffer: true });
      if (!gl) throw new Error("WebGL2 not available");
      prog = ns.program(gl, VS, FS);
      const raw = (s) => Uint8Array.from(atob(s), (c) => c.charCodeAt(0));
      const idx = raw(D.index), wt = new Float32Array(raw(D.weight).buffer), n = wt.length;
      const P = new Float32Array(n * 3), base = new Float32Array(n * 7), sorted = new Float32Array(n * 7), depth = new Float32Array(n), order = new Uint32Array(n);
      for (let i = 0; i < n; i++) {
        for (let a = 0; a < 3; a++) {
          const j = idx[3 * i + a];
          P[3 * i + a] = base[7 * i + a] = (2 * D.axes[a][j] - 1) * BOX[a];
          base[7 * i + 3 + a] = 0.6 * D.widths[a][j] * 2 * BOX[a];
        }
        base[7 * i + 6] = wt[i]; order[i] = i;
      }
      const vao = gl.createVertexArray(); gl.bindVertexArray(vao);
      gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer());
      gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 1, -1, -1, 1, 1, 1]), gl.STATIC_DRAW);
      gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
      const buf = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, buf); gl.bufferData(gl.ARRAY_BUFFER, sorted.byteLength, gl.DYNAMIC_DRAW);
      [[1, 3, 0], [2, 3, 12], [3, 1, 24]].forEach(([l, s, o]) => { gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l, s, gl.FLOAT, false, 28, o); gl.vertexAttribDivisor(l, 1); });

      const basis = () => ns.basis(cam);
      const label = {}; for (const e of figure.querySelectorAll("[data-axis]")) label[e.dataset.axis] = e;
      const draw = () => {
        const s = +slider.value / 1000, cut = s >= 1 ? 9 : (2 * s - 1) * BOX[0];
        const dpr = Math.min(devicePixelRatio || 1, 1.75), w = Math.round(canvas.clientWidth * dpr), h = Math.round(canvas.clientHeight * dpr);
        if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
        const [r, u, b] = basis(), F = 2.85 * Math.min(1, w / h / 1.5);
        let m = 0;
        for (let i = 0; i < n; i++) if (P[3 * i] <= cut) { depth[i] = P[3 * i] * b[0] + P[3 * i + 1] * b[1] + P[3 * i + 2] * b[2]; order[m++] = i; }
        const list = order.subarray(0, m).sort((x, y) => depth[x] - depth[y]);         // far to near
        for (let i = 0; i < m; i++) sorted.set(base.subarray(7 * list[i], 7 * list[i] + 7), 7 * i);
        gl.viewport(0, 0, w, h); gl.clearColor(0, 0, 0, 0); gl.clear(gl.COLOR_BUFFER_BIT);
        gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
        gl.useProgram(prog.p); gl.bindVertexArray(vao); gl.bindBuffer(gl.ARRAY_BUFFER, buf); gl.bufferSubData(gl.ARRAY_BUFFER, 0, sorted, 0, 7 * m);
        gl.uniformMatrix3fv(prog.u("uView"), false, [r[0], u[0], b[0], r[1], u[1], b[1], r[2], u[2], b[2]]);
        gl.uniform1f(prog.u("uDist"), DIST); gl.uniform1f(prog.u("uF"), F); gl.uniform1f(prog.u("uGain"), GAIN); gl.uniform2f(prog.u("uRes"), w, h);
        gl.uniform3fv(prog.u("uPos"), ns.color("--plus")); gl.uniform3fv(prog.u("uNeg"), ns.color("--minus"));
        if (m) gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, m);
        // box and labels
        const cw = canvas.clientWidth, ch = canvas.clientHeight, dot = (a, c) => a[0] * c[0] + a[1] * c[1] + a[2] * c[2];
        const prj = (p) => { const z = DIST - dot(p, b); return [cw / 2 + (dot(p, r) * F * ch) / 2 / z, ch / 2 - (dot(p, u) * F * ch) / 2 / z]; };
        const V = (x, y, z) => prj([x * BOX[0], y * BOX[1], z * BOX[2]]), seg = (p, q) => `M${p[0].toFixed(1)} ${p[1].toFixed(1)}L${q[0].toFixed(1)} ${q[1].toFixed(1)}`;
        let d = ""; for (const p of [-1, 1]) for (const q of [-1, 1]) d += seg(V(-1, p, q), V(1, p, q)) + seg(V(p, -1, q), V(p, 1, q)) + seg(V(p, q, -1), V(p, q, 1));
        frame.setAttribute("viewBox", `0 0 ${cw} ${ch}`);
        const x = s * 2 - 1, plane = s > 0 && s < 1 ? `<path class="cut" d="M${[V(x, -1, -1), V(x, 1, -1), V(x, 1, 1), V(x, -1, 1)].map((p) => p.map((c) => c.toFixed(1)).join(" ")).join("L")}Z"/>` : "";
        frame.innerHTML = `<path class="box" d="${d}"/>${plane}`;
        const mid = V(0, 0, 0), near = b[2] > 0 ? 1 : -1, side = b[0] > 0 ? 1 : -1;
        const put = (e, p, away) => {                              // label pushed off the box, away from its centre
          const dx = p[0] - mid[0], dy = p[1] - mid[1], l = Math.hypot(dx, dy) || 1;
          e.style.transform = `translate(-50%,-50%) translate(${(p[0] + (dx / l) * away).toFixed(1)}px,${(p[1] + (dy / l) * away).toFixed(1)}px)`;
        };
        put(label.K, V(0, -1, near), 20); put(label.K0, V(-1, -1, near), 13); put(label.K1, V(1, -1, near), 14);
        put(label.u, V(-side, 0, near), 16); put(label.v, V(side, -1, 0), 18);
      };
      ask = ns.scheduler(canvas, draw);
      ns.orbit(canvas, cam, ask);
      figure.classList.add("live");
    } catch (e) { ns.fail(figure, e); }

    // ---- controls
    let run = 0;
    const set = (s) => { slider.value = Math.round(s * 1000); readout(s); ask(); };
    const stop = () => { run = 0; play.textContent = play.dataset.label; };
    slider.addEventListener("input", () => { stop(); readout(+slider.value / 1000); ask(); });
    play.dataset.label = play.textContent;
    play.addEventListener("click", () => {
      if (run) return stop();
      const id = (run = performance.now()), from = +slider.value >= 1000 ? 0 : +slider.value / 1000, ms = 9000;
      play.textContent = play.dataset.stop;
      const tick = (t) => { if (run !== id) return; const s = Math.min(1, from + Math.max(0, t - id) / ms); set(s); if (s < 1) requestAnimationFrame(tick); else stop(); };
      requestAnimationFrame(tick);
    });
    set(1);
  };
})(window.IIC);
