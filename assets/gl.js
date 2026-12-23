// Small WebGL2 helpers shared by the two figures. No dependencies.
window.IIC = window.IIC || {};
(function (ns) {
  "use strict";
  ns.program = function (gl, vs, fs) {
    const p = gl.createProgram();
    for (const [type, src] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
      const s = gl.createShader(type);
      gl.shaderSource(s, "#version 300 es\n" + src);
      gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s) || "shader");
      gl.attachShader(p, s);
    }
    gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p) || "link");
    const cache = {};
    return { p, u: (n) => (n in cache ? cache[n] : (cache[n] = gl.getUniformLocation(p, n))) };
  };
  // CSS custom property (#rrggbb) -> linear-ish rgb triple in 0..1
  ns.color = function (name) {
    const v = getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    return [1, 3, 5].map((i) => parseInt(v.slice(i, i + 2), 16) / 255);
  };
  // Camera at DIST * back, looking at the origin: rows right, up, back.
  ns.basis = function (cam) {
    const cy = Math.cos(cam.yaw), sy = Math.sin(cam.yaw), cp = Math.cos(cam.pitch), sp = Math.sin(cam.pitch);
    return [[cy, 0, -sy], [-sy * sp, cp, -cy * sp], [sy * cp, sp, cy * cp]];
  };
  // Orbit control: drag with mouse, pen or one finger; arrow keys when focused. Vertical page scroll stays free on touch.
  ns.orbit = function (canvas, cam, change) {
    let last = null;
    const clamp = (v, a, b) => Math.min(b, Math.max(a, v));
    const move = (dx, dy) => {
      cam.yaw = clamp(cam.yaw - dx, cam.yawMin, cam.yawMax);
      cam.pitch = clamp(cam.pitch + dy, cam.pitchMin, cam.pitchMax);
      change(true);
    };
    canvas.style.touchAction = "pan-y";
    canvas.addEventListener("pointerdown", (e) => { last = [e.clientX, e.clientY]; canvas.setPointerCapture(e.pointerId); });
    canvas.addEventListener("pointermove", (e) => {
      if (!last) return;
      move((e.clientX - last[0]) * 0.008, (e.clientY - last[1]) * 0.006);
      last = [e.clientX, e.clientY];
    });
    const end = () => { if (last) { last = null; change(false); } };
    canvas.addEventListener("pointerup", end);
    canvas.addEventListener("pointercancel", end);
    canvas.addEventListener("keydown", (e) => {
      const d = { ArrowLeft: [-0.12, 0], ArrowRight: [0.12, 0], ArrowUp: [0, -0.1], ArrowDown: [0, 0.1] }[e.key];
      if (d) { e.preventDefault(); move(d[0], d[1]); change(false); }
    });
  };
  // Calls draw() at most once per frame, only while the canvas is on screen; redraws on resize and theme change.
  ns.scheduler = function (canvas, draw) {
    let queued = false, visible = true, dirty = true;
    const run = () => { queued = false; if (!visible) return; dirty = false; draw(); };
    const ask = () => { dirty = true; if (!queued) { queued = true; requestAnimationFrame(run); } };
    new IntersectionObserver((es) => { visible = es[es.length - 1].isIntersecting; if (visible && dirty) ask(); }, { rootMargin: "120px" }).observe(canvas);
    new ResizeObserver(ask).observe(canvas);
    matchMedia("(prefers-color-scheme: dark)").addEventListener("change", ask);
    return ask;
  };
  ns.fail = function (figure, err) {
    figure.classList.add("no-gl");
    if (err) console.warn("figure falls back to the still image:", err.message || err);
  };
})(window.IIC);
