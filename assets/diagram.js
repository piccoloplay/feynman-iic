// The Feynman graph as a solid object: every line is a signed distance function, drawn by sphere tracing.
// Topology and momentum labels are those of code/amplitudes.frm.
(function (ns) {
  "use strict";
  const A = [0, 0.92, 0], FOOT = 1.12, FLOOR = -1.02;               // external vertex, feet of the electron line
  const LEG = Math.hypot(FOOT, A[1] - FLOOR);
  const at = (side, t) => [side * FOOT * t, A[1] + (FLOOR - A[1]) * t, 0];

  // t = position along a leg (0 external vertex, 1 foot). side +1 is the incoming electron, right leg.
  const GRAPHS = {
    schwinger: { side: 1, a: 0.5, b: 0.62, outer: 0.56, grow: 0 },
    IIc: { side: 1, a: 0.27, b: 0.83, outer: 0.56, grow: 1 },
    mirror: { side: -1, a: 0.27, b: 0.83, outer: 0.56, grow: 1 },
    IId: { side: 1, a: 0.2, b: 0.58, outer: 0.8, grow: 1 },
  };

  const FS = `precision highp float;
out vec4 frag;
uniform vec2 uRes; uniform mat3 uCam; uniform float uDist, uF, uShift;
uniform float uSide, uA, uB, uOuter, uGrow; uniform int uPick, uSteps;
uniform vec3 uPaper, uInk, uPhK, uPhL; uniform float uDark;
const vec2 APEX = vec2(${A[0].toFixed(3)}, ${A[1].toFixed(3)});
const vec2 DIR = vec2(${(FOOT / LEG).toFixed(6)}, ${((FLOOR - A[1]) / LEG).toFixed(6)});
const float LEG = ${LEG.toFixed(6)};
const float WALL = -0.42;

float capsule(vec3 p, vec3 a, vec3 b, float r) {
  vec3 pa = p - a, ba = b - a; float h = clamp(dot(pa, ba) / dot(ba, ba), 0., 1.);
  return length(pa - ba * h) - r;
}
float cone(vec3 p, vec3 c, vec3 d, float h, float r) {              // arrow head: tip along d
  float y = dot(p - c, d); float q = length(p - c - d * y);
  float s = clamp((h - y) / (2. * h), 0., 1.);
  float side = (q - r * s) * .86;
  return max(side, abs(y) - h);
}
float wave(vec3 p, vec3 a, vec3 b, float r) {                       // straight photon, in the plane of the graph
  vec3 d = b - a; float L = length(d); d /= L;
  float s = clamp(dot(p - a, d), 0., L), n = max(1., floor(L / .235 + .5)), k = 6.2831853 * n / L;
  vec3 q = p - a - d * s; vec3 up = vec3(-d.y, d.x, 0.);
  float w = dot(q, up) - .062 * sin(k * s) * smoothstep(0., .06, min(s, L - s) + .02);
  return (length(vec2(w, length(q - up * dot(q, up)))) - r) * .62;
}
float arcWave(vec3 p, vec3 a, vec3 b, vec3 outw, float bulge, float r) { // photon on a circular arc through a and b
  vec3 e = b - a; float c = length(e); e /= c;
  float R = (c * c * .25 + bulge * bulge) / (2. * bulge);
  vec3 o = (a + b) * .5 - outw * (R - bulge); vec3 q = p - o;
  float half_ = asin(clamp(c * .5 / R, 0., 1.)); if (bulge > c * .5) half_ = 3.14159265 - half_;
  float f = clamp(atan(dot(q, e), dot(q, outw)), -half_, half_);
  float len = 2. * half_ * R, s = (f + half_) * R, n = max(1., floor(len / .235 + .5));
  vec3 rad = outw * cos(f) + e * sin(f);
  vec3 g = q - rad * (R + .058 * sin(6.2831853 * n * s / len) * smoothstep(0., .06, min(s, len - s) + .02));
  return (length(g) - r) * .62;
}
float smin(float a, float b, float k) { float h = max(k - abs(a - b), 0.) / k; return min(a, b) - h * h * k * .25; }

vec3 leg(float side, float t) { return vec3(APEX.x + side * DIR.x * LEG * t, APEX.y + DIR.y * LEG * t, 0.); }
// x: distance, y: which line (0 electron, 1 photon k, 2 photon l, 3 external photon)
vec2 map(vec3 p) {
  float re = .042;
  float d = min(capsule(p, vec3(APEX, 0.), leg(1., 1.), re), capsule(p, vec3(APEX, 0.), leg(-1., 1.), re));
  vec3 v1 = leg(uSide, uA), v2 = leg(uSide, uB), o1 = leg(1., uOuter), o2 = leg(-1., uOuter);
  float s = .078;
  d = smin(d, length(p - vec3(APEX, 0.)) - s, .05);
  d = smin(d, min(length(p - o1), length(p - o2)) - s, .05);
  if (uGrow > .01) d = smin(d, min(length(p - v1), length(p - v2)) - s * uGrow, .05);
  // arrow heads, one per segment: the electron climbs the right leg and leaves by the left one
  vec3 dr = vec3(-DIR.x, -DIR.y, 0.), dl = vec3(-DIR.x, DIR.y, 0.);
  float side = p.x >= 0. ? 1. : -1.; vec3 fl = side > 0. ? dr : dl;
  float t0 = uOuter, t1 = uOuter, t2 = 1.;
  if (side == uSide && uGrow > .01) { t0 = min(uA, uOuter); t1 = uA + uB + uOuter - min(uA, uOuter) - max(uB, uOuter); t2 = max(uB, uOuter); }
  float h = .062, r = .098;
  d = min(d, cone(p, leg(side, t0 * .5 + (side > 0. ? .0 : .012)), fl, h, r));
  if (side == uSide && uGrow > .01) {
    if (t1 - t0 > .15) d = min(d, cone(p, leg(side, (t0 + t1) * .5), fl, h, r));
    if (t2 - t1 > .15) d = min(d, cone(p, leg(side, (t1 + t2) * .5), fl, h, r));
    d = min(d, cone(p, leg(side, (t2 + 1.) * .5 + .02), fl, h, r));
  } else d = min(d, cone(p, leg(side, (t0 + 1.) * .5), fl, h, r));
  vec2 res = vec2(d, 0.);
  float k = wave(p, o2, o1, .036); if (k < res.x) res = vec2(k, 1.);
  float q = wave(p, vec3(APEX, 0.), vec3(APEX.x, APEX.y + .66, 0.), .03); if (q < res.x) res = vec2(q, 3.);
  if (uGrow > .01) {
    vec3 outw = normalize(vec3(-DIR.y * uSide * .82, DIR.x * .82, .57));
    float l = arcWave(p, v1, v2, outw, mix(.02, .40 * (uB - uA) / .56 + .06, uGrow), .036 * uGrow); if (l < res.x) res = vec2(l, 2.);
  }
  return res;
}
vec3 normal(vec3 p) {
  vec2 e = vec2(1., -1.) * .0012;
  return normalize(e.xyy * map(p + e.xyy).x + e.yyx * map(p + e.yyx).x + e.yxy * map(p + e.yxy).x + e.xxx * map(p + e.xxx).x);
}
float shadow(vec3 p, vec3 l) {
  float s = 1., t = .03;
  for (int i = 0; i < 34; i++) { float h = map(p + l * t).x; s = min(s, 5.5 * h / t); t += clamp(h * .8, .02, .12); if (s < .02 || t > 1.9) break; }
  s = clamp(s, 0., 1.); return s * s * (3. - 2. * s);
}
void main() {
  vec2 uv = (gl_FragCoord.xy * 2. - uRes) / uRes.y; uv.y += uShift;
  vec3 ro = uCam * vec3(0., 0., uDist), rd = uCam * normalize(vec3(uv, -uF));
  vec3 L = normalize(vec3(-.45, .75, .95));
  float tw = (WALL - ro.z) / rd.z; if (rd.z >= 0.) tw = 40.;
  float t = uDist - 2.6; vec2 h = vec2(1.); bool hit = false;
  for (int i = 0; i < uSteps; i++) { h = map(ro + rd * t); if (h.x < .0011) { hit = true; break; } t += h.x * .95; if (t > tw || t > 9.) break; }
  vec3 col = uPaper;
  if (hit) {
    vec3 p = ro + rd * t, n = normal(p); int id = int(h.y + .5);
    vec3 base = id == 1 ? uPhK : id == 2 ? uPhL : uInk;
    if (id == 3) base = mix(uInk, uPaper, .35);
    float dif = clamp(dot(n, L), 0., 1.), sh = shadow(p + n * .01, L);
    float ao = clamp(map(p + n * .09).x / .09, 0., 1.);
    vec3 hv = normalize(L - rd); float sp = pow(clamp(dot(n, hv), 0., 1.), 42.);
    col = base * (.42 + .2 * n.y * .5 + .2 * ao + .62 * dif * sh) + mix(.10, .22, uDark) * sp * sh;
    if (uPick >= 0 && uPick != id && uPick < 4) col = mix(col, uPaper, .55);
  } else if (tw < 30.) {
    vec3 p = ro + rd * tw; float r = length(p.xy);
    if (r < 2.4) { float s = shadow(p + vec3(0., 0., .004), L); col = mix(uPaper, uPaper * mix(vec3(.70, .73, .80), vec3(.45), uDark), (1. - s) * .5 * smoothstep(2.4, 1.5, r)); }
  }
  frag = vec4(col, 1.);
}`;
  const VS = `void main(){ vec2 p = vec2((gl_VertexID << 1) & 2, gl_VertexID & 2); gl_Position = vec4(p * 2. - 1., 0., 1.); }`;

  // Labels: where they sit and which entry of the text table they open. off = displacement in graph units.
  function labels(name, g) {
    const s = g.side, mid = (x, y) => (x + y) / 2;
    const L = [];
    const add = (id, tex, side, t, off) => L.push({ id, tex, p: at(side, t), off });
    const O = 0.3;
    if (name === "schwinger") {
      add("p1k", "p_1-k", 1, 0.28, [O, 0.06]); add("p2k", "p_2-k", -1, 0.28, [-O, 0.06]);
      add("p1", "p_1", 1, 0.82, [0.2, 0.04]); add("p2", "p_2", -1, 0.82, [-0.2, 0.04]);
    } else if (name === "IId") {
      add("p1k", "p_1-k", 1, 0.09, [O + 0.02, 0.1]); add("p1kl", "p_1-k-l", 1, mid(g.a, g.b), [-0.37, -0.05]);
      add("p1k", "p_1-k", 1, mid(g.b, g.outer) + 0.0, [0.31, 0.08]);
      add("p2k", "p_2-k", -1, 0.4, [-O, 0.06]); add("p1", "p_1", 1, 0.93, [0.2, 0.05]); add("p2", "p_2", -1, 0.93, [-0.2, 0.05]);
      L.push({ id: "l", tex: "l", p: [at(1, mid(g.a, g.b))[0] + 0.45, at(1, mid(g.a, g.b))[1] + 0.3, 0.2] });
    } else {
      const m = name === "mirror", a = m ? "p2" : "p1", ta = m ? "p_2" : "p_1", b = m ? "p1" : "p2", tb = m ? "p_1" : "p_2";
      add(a + "k", ta + "-k", s, 0.125, [s * (O + 0.02), 0.1]);
      add(a + "kl", ta + "-k-l", s, mid(g.a, g.outer), [-s * 0.36, -0.07]);
      add(a + "l", ta + "-l", s, mid(g.outer, g.b), [-s * 0.3, -0.08]);
      add(a, ta, s, 0.95, [s * 0.2, 0.05]);
      add(b + "k", tb + "-k", -s, 0.28, [-s * O, 0.06]); add(b, tb, -s, 0.82, [-s * 0.2, 0.04]);
      L.push({ id: "l", tex: "l", p: [at(s, mid(g.a, g.b))[0] + s * 0.55, at(s, mid(g.a, g.b))[1] + 0.36, 0.25] });
    }
    const yk = at(1, g.outer)[1];
    L.push({ id: "k", tex: "k", p: [name === "IId" ? 0 : -0.12, yk - 0.2, 0] });
    L.push({ id: "q", tex: "q", p: [0.2, A[1] + 0.42, 0] });
    return L;
  }
  const PICK = { k: 1, l: 2, q: 3 };

  ns.diagram = function (figure) {
    const canvas = figure.querySelector("canvas"), layer = figure.querySelector(".labels"), read = figure.querySelector("[data-read]");
    const table = JSON.parse(figure.querySelector("script[type='application/json']").textContent);
    let gl, prog;
    try {
      gl = canvas.getContext("webgl2", { antialias: false, preserveDrawingBuffer: true });
      if (!gl) throw new Error("WebGL2 not available");
      prog = ns.program(gl, VS, FS);
    } catch (e) { return ns.fail(figure, e); }
    const cam = { yaw: 0.36, pitch: 0.06, yawMin: -0.8, yawMax: 0.8, pitchMin: -0.45, pitchMax: 0.5 };
    const F = 3.35, DIST = 5.1, SHIFT = 0.17;
    let name = "IIc", now = { ...GRAPHS.IIc }, anim = null, moving = false, picked = null, tags = [];
    const still = matchMedia("(prefers-reduced-motion: reduce)");

    const basis = () => ns.basis(cam);
    function place() {
      const [r, u, b] = basis(), w = canvas.clientWidth, h = canvas.clientHeight;
      const dot = (a, c) => a[0] * c[0] + a[1] * c[1] + a[2] * c[2];
      for (const t of tags) {
        const o = t.off || [0, 0], far = Math.max(1, 520 / h), p = [t.p[0] + o[0] * far, t.p[1] + o[1], t.p[2]];   // small screens: labels further out
        const z = DIST - dot(p, b), x = (dot(p, r) * F) / z, y = (dot(p, u) * F) / z - SHIFT;
        t.el.style.transform = `translate(-50%,-50%) translate(${(w / 2 + (x * h) / 2).toFixed(1)}px,${(h / 2 - (y * h) / 2).toFixed(1)}px)`;
      }
    }
    let share = 1;                                                 // resolution share, lowered if the device is slow
    function draw() {
      if (anim) {
        const s = Math.min(1, (performance.now() - anim.t0) / anim.ms), e = s * s * (3 - 2 * s);
        for (const k of ["a", "b", "outer", "grow"]) now[k] = anim.from[k] + (anim.to[k] - anim.from[k]) * e;
        if (s >= 1) { const next = anim.next; anim = null; if (next) next(); else layer.classList.remove("hidden"); }
      }
      const busy = moving || anim, t0 = performance.now();
      const dpr = Math.min(devicePixelRatio || 1, 2) * (busy ? 0.5 * share : 1);
      const w = Math.max(2, Math.round(canvas.clientWidth * dpr)), h = Math.max(2, Math.round(canvas.clientHeight * dpr));
      if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
      gl.viewport(0, 0, w, h);
      gl.useProgram(prog.p);
      const [r, u, b] = basis();
      gl.uniform2f(prog.u("uRes"), w, h);
      gl.uniformMatrix3fv(prog.u("uCam"), false, [...r, ...u, ...b]);
      gl.uniform1f(prog.u("uDist"), DIST); gl.uniform1f(prog.u("uF"), F); gl.uniform1f(prog.u("uShift"), SHIFT);
      gl.uniform1f(prog.u("uSide"), now.side); gl.uniform1f(prog.u("uA"), now.a); gl.uniform1f(prog.u("uB"), now.b);
      gl.uniform1f(prog.u("uOuter"), now.outer); gl.uniform1f(prog.u("uGrow"), now.grow);
      gl.uniform1i(prog.u("uPick"), picked === null ? -1 : picked in PICK ? PICK[picked] : 0);
      gl.uniform1i(prog.u("uSteps"), busy ? 64 : 110);
      gl.uniform3fv(prog.u("uPaper"), ns.color("--paper")); gl.uniform3fv(prog.u("uInk"), ns.color("--line"));
      gl.uniform3fv(prog.u("uPhK"), ns.color("--photon-k")); gl.uniform3fv(prog.u("uPhL"), ns.color("--photon-l"));
      gl.uniform1f(prog.u("uDark"), matchMedia("(prefers-color-scheme: dark)").matches ? 1 : 0);
      gl.drawArrays(gl.TRIANGLES, 0, 3);
      place();
      if (busy) { gl.finish(); const ms = performance.now() - t0; if (ms > 40) share = Math.max(0.5, share * 0.85); }
      if (anim) ask();
    }
    const ask = ns.scheduler(canvas, draw);
    ns.orbit(canvas, cam, (m) => { moving = m; ask(); });

    function show(id) {
      picked = id;
      for (const t of tags) t.el.setAttribute("aria-pressed", String(t.id === id));
      const e = id ? table.lines[id] : table.graphs[name];
      read.innerHTML = "";
      const h = document.createElement("strong"), p = document.createElement("p");
      h.textContent = e.name; p.textContent = e.text;
      read.append(h, p);
      if (e.tex) { const m = document.createElement("div"); m.className = "read-tex"; katex.render(e.tex, m, { throwOnError: false }); read.insertBefore(m, p); }
      ask();
    }
    function retag() {
      layer.textContent = "";
      tags = labels(name, GRAPHS[name]).map((t) => {
        const el = document.createElement("button");
        el.type = "button"; el.className = "tag" + (t.id === "k" ? " tag-k" : t.id === "l" ? " tag-l" : "");
        el.setAttribute("aria-label", table.lines[t.id].name);
        katex.render(t.tex, el, { throwOnError: false });
        el.addEventListener("click", () => show(picked === t.id ? null : t.id));
        layer.append(el);
        return { ...t, el };
      });
    }
    function go(next) {
      if (next === name) return show(null);
      name = next;
      const to = GRAPHS[next];
      retag(); show(null);
      if (still.matches) { now = { ...to }; anim = null; return ask(); }
      layer.classList.add("hidden");
      const step = (target, ms, then) => { anim = { from: { ...now }, to: target, t0: performance.now(), ms, next: then }; ask(); };
      if (to.side !== now.side && now.grow > 0.01)
        step({ ...now, a: 0.5, b: 0.62, grow: 0 }, 420, () => { now.side = to.side; step(to, 650); });
      else { now.side = to.side; step(to, 750); }
    }
    for (const b of figure.querySelectorAll("[data-graph]"))
      b.addEventListener("click", () => {
        for (const o of figure.querySelectorAll("[data-graph]")) o.setAttribute("aria-pressed", String(o === b));
        go(b.dataset.graph);
      });
    retag(); show(null);
    figure.classList.add("live");
  };
})(window.IIC);
